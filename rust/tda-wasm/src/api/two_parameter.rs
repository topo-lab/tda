//! Two-parameter persistence: the bindings `functionRipsPresentationFlat`,
//! `functionRipsPresentationFromMatrixFlat`, `degreeRipsPresentationFlat`,
//! `degreeRipsPresentationFromMatrixFlat`, `bifiltrationPresentationFlat`,
//! `multicriticalPresentationFlat`,
//! `presentationInvariantsFlat` and `presentationSliceFlat`, over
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
    function_rips_presentation_matrix, function_rips_presentation_points, Bifiltration, Line,
    MulticriticalBifiltration, Presentation,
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
    if lines.len() % 4 != 0 {
        return Err(Failure::range(
            "lines must hold four numbers per line (point, direction)",
        ));
    }
    let mut bars = Vec::new();
    let mut starts = Vec::with_capacity(lines.len() / 4 + 1);
    starts.push(0u32);
    for l in lines.chunks_exact(4) {
        let line = Line::new([l[0], l[1]], [l[2], l[3]]).map_err(payload)?;
        for bar in p.slice(&line) {
            bars.extend_from_slice(&bar);
        }
        starts.push((bars.len() / 2) as u32);
    }
    Ok((bars, starts))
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
}
