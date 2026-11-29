//! Two-parameter persistence: the bindings `functionRipsPresentationFlat`,
//! `functionRipsPresentationFromMatrixFlat`, `degreeRipsPresentationFlat`,
//! `degreeRipsPresentationFromMatrixFlat`, `bifiltrationPresentationFlat`,
//! `multicriticalPresentationFlat`,
//! `presentationInvariantsFlat`, `presentationSliceFlat`,
//! `presentationCoarsenFlat`, `firepPresentationFlat` and `pointFunctionFlat`, and the class `TwoParameterArrangement` (the
//! augmented arrangement, which stays in the module between calls), over
//! `rust/tda-core/src/two_parameter`.
//!
//! A presentation crosses the boundary as six arrays: the two axes, the
//! grades of the generators and of the relations as pairs of indices into
//! the axes, and the relations' generators in CSR form. The functions that
//! read a presentation take the same arrays back, so no state stays in the
//! module between calls.

use super::{non_negative as to_u32, payload, Failure, Out};
use tda_core::two_parameter::{
    degree_rips_presentation_matrix, degree_rips_presentation_points,
    function_rips_presentation_matrix, function_rips_presentation_points, minimal_presentation,
    point_function_matrix, point_function_points, Arrangement, Bifiltration, Firep, GradedMatrix,
    Line, MulticriticalBifiltration, PointFunction, Presentation,
};

/// A presentation as the six arrays.
#[derive(Debug, PartialEq)]
pub struct Flat {
    /// First coordinates of the grades, increasing.
    pub xs: Vec<f64>,
    /// Second coordinates, increasing.
    pub ys: Vec<f64>,
    /// `[x index, y index]` per generator.
    pub generators: Vec<u32>,
    /// `[x index, y index]` per relation.
    pub relations: Vec<u32>,
    /// CSR offsets of the relations.
    pub offsets: Vec<u32>,
    /// The generators of the relations.
    pub rows: Vec<u32>,
}

fn pairs(grid: &[(u32, u32)]) -> Vec<u32> {
    grid.iter().flat_map(|g| [g.0, g.1]).collect()
}

fn flat(p: &Presentation) -> Flat {
    Flat {
        xs: p.xs().to_vec(),
        ys: p.ys().to_vec(),
        generators: pairs(p.generator_grid()),
        relations: pairs(p.relation_grid()),
        offsets: p.offsets().to_vec(),
        rows: p.rows().to_vec(),
    }
}

fn unpairs(flat: &[u32], what: &str) -> Out<Vec<(u32, u32)>> {
    if flat.len() % 2 != 0 {
        return Err(Failure::range(format!(
            "presentation: {what} must hold two indices per grade"
        )));
    }
    Ok(flat.chunks_exact(2).map(|c| (c[0], c[1])).collect())
}

fn presentation(
    xs: &[f64],
    ys: &[f64],
    generators: &[u32],
    relations: &[u32],
    offsets: &[u32],
    rows: &[u32],
) -> Out<Presentation> {
    Presentation::from_parts(
        xs.to_vec(),
        ys.to_vec(),
        unpairs(generators, "generators")?,
        unpairs(relations, "relations")?,
        offsets.to_vec(),
        rows.to_vec(),
    )
    .map_err(payload)
}

/// `functionRipsPresentationFlat`.
pub fn function_rips_points(
    points: &[f64],
    dimension: i32,
    function: &[f64],
    threshold: f64,
    degree: i32,
) -> Out<Flat> {
    let dim = to_u32(dimension, "dimension")? as usize;
    let degree = to_u32(degree, "degree")?;
    function_rips_presentation_points(points, dim, function, threshold, degree)
        .map(|p| flat(&p))
        .map_err(payload)
}

/// `functionRipsPresentationFromMatrixFlat`.
pub fn function_rips_matrix(
    matrix: &[f64],
    num_points: i32,
    function: &[f64],
    threshold: f64,
    degree: i32,
) -> Out<Flat> {
    let n = to_u32(num_points, "num_points")? as usize;
    let degree = to_u32(degree, "degree")?;
    if matrix.len() != n * n {
        return Err(Failure::range(format!(
            "matrix must hold {n} x {n} entries, got {}",
            matrix.len()
        )));
    }
    function_rips_presentation_matrix(matrix, n, function, threshold, degree)
        .map(|p| flat(&p))
        .map_err(payload)
}

/// `bifiltrationPresentationFlat`: `grades` holds `[x, y]` per cell.
pub fn bifiltration(
    dims: &[u8],
    grades: &[f64],
    offsets: &[u32],
    facets: &[u32],
    degree: i32,
) -> Out<Flat> {
    let degree = to_u32(degree, "degree")?;
    if grades.len() != 2 * dims.len() {
        return Err(Failure::range(format!(
            "grades must hold two coordinates per cell ({}), got {}",
            2 * dims.len(),
            grades.len()
        )));
    }
    let grades = grades.chunks_exact(2).map(|c| [c[0], c[1]]).collect();
    let b = Bifiltration::new(dims.to_vec(), grades, offsets.to_vec(), facets.to_vec())
        .map_err(payload)?;
    b.minimal_presentation(degree)
        .map(|p| flat(&p))
        .map_err(payload)
}

/// `multicriticalPresentationFlat`: cell `k` has the grades
/// `grades[2 * grade_offsets[k]..2 * grade_offsets[k + 1]]`.
pub fn multicritical(
    dims: &[u8],
    grade_offsets: &[u32],
    grades: &[f64],
    offsets: &[u32],
    facets: &[u32],
    degree: i32,
) -> Out<Flat> {
    let degree = to_u32(degree, "degree")?;
    if grades.len() % 2 != 0 {
        return Err(Failure::range("grades must hold two coordinates per grade"));
    }
    let grades = grades.chunks_exact(2).map(|c| [c[0], c[1]]).collect();
    let b = MulticriticalBifiltration::new(
        dims.to_vec(),
        grade_offsets.to_vec(),
        grades,
        offsets.to_vec(),
        facets.to_vec(),
    )
    .map_err(payload)?;
    b.minimal_presentation(degree)
        .map(|p| flat(&p))
        .map_err(payload)
}

/// `degreeRipsPresentationFlat`.
pub fn degree_rips_points(
    points: &[f64],
    dimension: i32,
    threshold: f64,
    degree: i32,
) -> Out<Flat> {
    let dim = to_u32(dimension, "dimension")? as usize;
    let degree = to_u32(degree, "degree")?;
    degree_rips_presentation_points(points, dim, threshold, degree)
        .map(|p| flat(&p))
        .map_err(payload)
}

/// `degreeRipsPresentationFromMatrixFlat`.
pub fn degree_rips_matrix(
    matrix: &[f64],
    num_points: i32,
    threshold: f64,
    degree: i32,
) -> Out<Flat> {
    let n = to_u32(num_points, "num_points")? as usize;
    let degree = to_u32(degree, "degree")?;
    if matrix.len() != n * n {
        return Err(Failure::range(format!(
            "matrix must hold {n} x {n} entries, got {}",
            matrix.len()
        )));
    }
    degree_rips_presentation_matrix(matrix, n, threshold, degree)
        .map(|p| flat(&p))
        .map_err(payload)
}

/// What `presentationInvariantsFlat` returns.
#[derive(Debug, PartialEq)]
pub struct Invariants {
    /// `[x index, y index]` per relation among the relations.
    pub syzygies: Vec<u32>,
    /// The Hilbert function on the grid, row-major by `y`.
    pub hilbert: Vec<u32>,
}

/// `presentationInvariantsFlat`.
pub fn invariants(
    xs: &[f64],
    ys: &[f64],
    generators: &[u32],
    relations: &[u32],
    offsets: &[u32],
    rows: &[u32],
) -> Out<Invariants> {
    let p = presentation(xs, ys, generators, relations, offsets, rows)?;
    Ok(Invariants {
        syzygies: pairs(&p.second_syzygy_grid()),
        hilbert: p.hilbert_function().values,
    })
}

/// `presentationSliceFlat`: the barcode along each line of `lines` (`[point
/// x, point y, direction x, direction y]` per line), as `[birth, death]`
/// pairs in the line's parameter, with the CSR offsets of the lines (in
/// pairs).
#[allow(clippy::too_many_arguments)]
pub fn slices(
    xs: &[f64],
    ys: &[f64],
    generators: &[u32],
    relations: &[u32],
    offsets: &[u32],
    rows: &[u32],
    lines: &[f64],
) -> Out<(Vec<f64>, Vec<u32>)> {
    let p = presentation(xs, ys, generators, relations, offsets, rows)?;
    let lines = lines_of(lines)?;
    let mut bars = Vec::new();
    let mut starts = Vec::with_capacity(lines.len() + 1);
    starts.push(0u32);
    for line in &lines {
        for bar in p.slice(line) {
            bars.extend_from_slice(&bar);
        }
        starts.push((bars.len() / 2) as u32);
    }
    Ok((bars, starts))
}

fn lines_of(lines: &[f64]) -> Out<Vec<Line>> {
    if lines.len() % 4 != 0 {
        return Err(Failure::range(
            "lines must hold four numbers per line (point, direction)",
        ));
    }
    lines
        .chunks_exact(4)
        .map(|l| Line::new([l[0], l[1]], [l[2], l[3]]).map_err(payload))
        .collect()
}

/// A range `[lo, hi]` given as zero numbers (none) or two.
fn range_of(v: &[f64], name: &str) -> Out<Option<[f64; 2]>> {
    match v {
        [] => Ok(None),
        [lo, hi] => Ok(Some([*lo, *hi])),
        _ => Err(Failure::range(format!(
            "{name} must hold two numbers [lo, hi]"
        ))),
    }
}

/// `presentationCoarsenFlat`: the presentation coarsened onto RIVET's grids
/// of `xbins` and `ybins` bins (0: that axis as it is) over `x_range` and
/// `y_range` (empty: the range of the grades).
#[allow(clippy::too_many_arguments)]
pub fn coarsen(
    xs: &[f64],
    ys: &[f64],
    generators: &[u32],
    relations: &[u32],
    offsets: &[u32],
    rows: &[u32],
    xbins: i32,
    ybins: i32,
    x_range: &[f64],
    y_range: &[f64],
) -> Out<Flat> {
    let p = presentation(xs, ys, generators, relations, offsets, rows)?;
    let xbins = to_u32(xbins, "xbins")? as usize;
    let ybins = to_u32(ybins, "ybins")? as usize;
    let c = p
        .coarsen_bins(
            xbins,
            ybins,
            range_of(x_range, "xRange")?,
            range_of(y_range, "yRange")?,
        )
        .map_err(payload)?;
    Ok(flat(&c))
}

fn graded(grades: &[f64], offsets: &[u32], rows: &[u32], what: &str) -> Out<GradedMatrix> {
    if grades.len() % 2 != 0 {
        return Err(Failure::range(format!(
            "{what}.grades must hold two numbers per column"
        )));
    }
    Ok(GradedMatrix {
        grades: grades.chunks_exact(2).map(|g| [g[0], g[1]]).collect(),
        offsets: offsets.to_vec(),
        rows: rows.to_vec(),
    })
}

/// `firepPresentationFlat`: the minimal presentation of the homology at
/// the middle of a chain complex of free bigraded modules `C2 -> C1 -> C0`
/// (RIVET's FIRep), each map as its columns' grades and CSR rows.
#[allow(clippy::too_many_arguments)]
pub fn firep(
    high_grades: &[f64],
    high_offsets: &[u32],
    high_rows: &[u32],
    low_grades: &[f64],
    low_offsets: &[u32],
    low_rows: &[u32],
    low_rank: i32,
) -> Out<Flat> {
    let f = Firep {
        high: graded(high_grades, high_offsets, high_rows, "high")?,
        low: graded(low_grades, low_offsets, low_rows, "low")?,
        low_rank: to_u32(low_rank, "lowRank")? as usize,
    };
    minimal_presentation(&f).map(|p| flat(&p)).map_err(payload)
}

/// `pointFunctionFlat`: RIVET's built-in function `function` (0 ball
/// density, 1 Gaussian density, 2 eccentricity) on a point cloud
/// (`dimension > 0`, `data` row-major) or on an `n x n` distance matrix
/// (`dimension == 0`, `n` from `data`'s length); `parameter` NaN for RIVET's
/// default.
pub fn point_function(
    data: &[f64],
    dimension: i32,
    function: i32,
    parameter: f64,
) -> Out<Vec<f64>> {
    let f = match function {
        0 => PointFunction::BallDensity,
        1 => PointFunction::Gaussian,
        2 => PointFunction::Eccentricity,
        _ => {
            return Err(Failure::range(format!(
                "function must be 0, 1 or 2, got {function}"
            )))
        }
    };
    let parameter = if parameter.is_nan() {
        None
    } else {
        Some(parameter)
    };
    let dim = to_u32(dimension, "dimension")? as usize;
    if dim > 0 {
        return point_function_points(data, dim, f, parameter).map_err(payload);
    }
    let n = (data.len() as f64).sqrt().round() as usize;
    if n * n != data.len() {
        return Err(Failure::range(format!(
            "a distance matrix must hold n x n entries, got {}",
            data.len()
        )));
    }
    point_function_matrix(data, n, f, parameter).map_err(payload)
}

/// The augmented arrangement held by the class `TwoParameterArrangement`.
#[derive(Debug)]
pub struct ArrangementHandle {
    arrangement: Arrangement,
    xs: Vec<f64>,
    ys: Vec<f64>,
}

impl ArrangementHandle {
    /// Builds the arrangement of a presentation given as its six arrays.
    pub fn new(
        xs: &[f64],
        ys: &[f64],
        generators: &[u32],
        relations: &[u32],
        offsets: &[u32],
        rows: &[u32],
    ) -> Out<ArrangementHandle> {
        let p = presentation(xs, ys, generators, relations, offsets, rows)?;
        let arrangement = p.arrangement().map_err(payload)?;
        Ok(ArrangementHandle {
            arrangement,
            xs: xs.to_vec(),
            ys: ys.to_vec(),
        })
    }

    /// `[anchors, vertices, faces, templates, transpositions, reductions]`.
    pub fn stats(&self) -> Vec<f64> {
        let s = self.arrangement.stats();
        vec![
            s.anchors as f64,
            s.vertices as f64,
            s.faces as f64,
            s.templates as f64,
            s.transpositions as f64,
            s.reductions as f64,
        ]
    }

    /// The anchors as grades `[x, y, ...]`.
    pub fn anchors(&self) -> Vec<f64> {
        self.arrangement
            .anchors()
            .iter()
            .flat_map(|&(ix, iy)| [self.xs[ix as usize], self.ys[iy as usize]])
            .collect()
    }

    /// The barcodes along `lines`, laid out as `presentationSliceFlat`'s.
    pub fn barcodes(&self, lines: &[f64]) -> Out<(Vec<f64>, Vec<u32>)> {
        let lines = lines_of(lines)?;
        let mut bars = Vec::new();
        let mut starts = Vec::with_capacity(lines.len() + 1);
        starts.push(0u32);
        for barcode in self.arrangement.barcodes(&lines) {
            for bar in barcode {
                bars.extend_from_slice(&bar);
            }
            starts.push((bars.len() / 2) as u32);
        }
        Ok((bars, starts))
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn a_presentation_survives_the_round_trip() {
        // Four points on a square, one in the middle with a large value.
        let points = [0.0, 0.0, 1.0, 0.0, 1.0, 1.0, 0.0, 1.0, 0.5, 0.5];
        let function = [0.0, 0.0, 0.0, 0.0, 1.0];
        let f = function_rips_points(&points, 2, &function, f64::INFINITY, 1).unwrap();
        assert_eq!(f.generators.len(), 2);
        let i = invariants(
            &f.xs,
            &f.ys,
            &f.generators,
            &f.relations,
            &f.offsets,
            &f.rows,
        )
        .unwrap();
        assert_eq!(i.hilbert.len(), f.xs.len() * f.ys.len());
        // Along the second axis at function value 0 the square is born at
        // side length 1 and dies at its diagonal.
        let (bars, starts) = slices(
            &f.xs,
            &f.ys,
            &f.generators,
            &f.relations,
            &f.offsets,
            &f.rows,
            &[0.0, 0.0, 0.0, 1.0],
        )
        .unwrap();
        assert_eq!(starts, vec![0, 1]);
        assert_eq!(bars, vec![1.0, 2f64.sqrt()]);
        let e = slices(
            &f.xs,
            &f.ys,
            &f.generators,
            &f.relations,
            &f.offsets,
            &f.rows,
            &[0.0; 3],
        )
        .unwrap_err();
        assert!(e.range);
        let e = function_rips_points(&points, 2, &function[..4], f64::INFINITY, 1).unwrap_err();
        assert!(e.range, "{e:?}");
    }

    #[test]
    fn the_arrangement_answers_as_the_slices() {
        let points = [
            0.0, 0.0, 1.0, 0.0, 1.0, 1.0, 0.0, 1.0, 0.5, 0.5, 2.0, 0.3, 1.7, 1.2,
        ];
        let function = [0.0, 1.0, 0.0, 2.0, 1.0, 3.0, 2.0];
        let f = function_rips_points(&points, 2, &function, f64::INFINITY, 1).unwrap();
        let h = ArrangementHandle::new(
            &f.xs,
            &f.ys,
            &f.generators,
            &f.relations,
            &f.offsets,
            &f.rows,
        )
        .unwrap();
        let lines = [
            0.0, 0.0, 1.0, 1.0, 0.5, 0.2, 0.3, 1.0, 1.0, 0.0, 0.0, 1.0, 0.0, 0.7, 1.0, 0.0,
        ];
        assert_eq!(
            h.barcodes(&lines).unwrap(),
            slices(
                &f.xs,
                &f.ys,
                &f.generators,
                &f.relations,
                &f.offsets,
                &f.rows,
                &lines
            )
            .unwrap()
        );
        assert_eq!(h.stats().len(), 6);
        assert_eq!(h.anchors().len(), 2 * h.stats()[0] as usize);
        assert!(h.barcodes(&lines[..3]).is_err());
        let c = coarsen(
            &f.xs,
            &f.ys,
            &f.generators,
            &f.relations,
            &f.offsets,
            &f.rows,
            2,
            0,
            &[],
            &[],
        )
        .unwrap();
        assert!(c.xs.len() <= 2);
        assert!(coarsen(
            &f.xs,
            &f.ys,
            &f.generators,
            &f.relations,
            &f.offsets,
            &f.rows,
            2,
            0,
            &[1.0],
            &[]
        )
        .is_err());
        assert!(coarsen(
            &f.xs,
            &f.ys,
            &f.generators,
            &f.relations,
            &f.offsets,
            &f.rows,
            -1,
            0,
            &[],
            &[]
        )
        .is_err());
    }
}
