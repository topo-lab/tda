//! Two-parameter persistence: the bindings `functionRipsPresentationFlat`,
//! `functionRipsPresentationFromMatrixFlat`, `degreeRipsPresentationFlat`,
//! `degreeRipsPresentationFromMatrixFlat`, `bifiltrationPresentationFlat`,
//! `multicriticalPresentationFlat`, `presentationInvariantsFlat`,
//! `presentationSliceFlat`, `presentationCoarsenFlat`,
//! `firepPresentationFlat`, `rivetInputFlat` and `rivetPresentationFlat`, and
//! the class `TwoParameterArrangement` (the augmented arrangement, which
//! stays in the module between calls), over `rust/tda-core/src/two_parameter`.
//!
//! A presentation crosses the boundary as six arrays: the two axes, the
//! grades of the generators and of the relations as pairs of indices into
//! the axes, and the relations' generators in CSR form. The functions that
//! read a presentation take the same arrays back, so no state stays in the
//! module between calls. The text of a RIVET input file crosses as its
//! UTF-8 bytes.

use super::{non_negative as to_u32, payload, Failure, Out};
use tda_core::two_parameter::{
    degree_rips_presentation_matrix, degree_rips_presentation_points,
    function_rips_presentation_matrix, function_rips_presentation_points, minimal_presentation,
    parse_rivet_input, rivet_presentation, Arrangement, Bifiltration, Firep, GradedMatrix, Line,
    MulticriticalBifiltration, Presentation, RivetError, RivetInput,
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

/// Barcodes along lines, as `presentationSliceFlat` and
/// `TwoParameterArrangement.barcodes` return them.
#[derive(Debug, PartialEq)]
pub struct Barcodes {
    /// `[birth, death]` per bar in the line's parameter, the lines'
    /// barcodes end to end.
    pub pairs: Vec<f64>,
    /// CSR offsets of the lines' barcodes, in bars (one more than the lines).
    pub offsets: Vec<u32>,
    /// `[point x, point y, direction x, direction y]` per line: the line the
    /// barcode is along, as [`Line`] built it (a unit direction).
    pub lines: Vec<f64>,
}

impl Barcodes {
    fn of(lines: &[Line], barcodes: impl Iterator<Item = Vec<[f64; 2]>>) -> Barcodes {
        let mut pairs = Vec::new();
        let mut offsets = Vec::with_capacity(lines.len() + 1);
        offsets.push(0u32);
        for barcode in barcodes {
            for bar in barcode {
                pairs.extend_from_slice(&bar);
            }
            offsets.push((pairs.len() / 2) as u32);
        }
        let lines = lines
            .iter()
            .flat_map(|l| {
                let (p, d) = (l.point(), l.direction());
                [p[0], p[1], d[0], d[1]]
            })
            .collect();
        Barcodes {
            pairs,
            offsets,
            lines,
        }
    }
}

/// `presentationSliceFlat`: the barcode along each line of `lines` (see
/// [`lines_of`]).
#[allow(clippy::too_many_arguments)]
pub fn slices(
    xs: &[f64],
    ys: &[f64],
    generators: &[u32],
    relations: &[u32],
    offsets: &[u32],
    rows: &[u32],
    lines: &[f64],
    angles: &[u8],
) -> Out<Barcodes> {
    let p = presentation(xs, ys, generators, relations, offsets, rows)?;
    let lines = lines_of(lines, angles)?;
    Ok(Barcodes::of(&lines, lines.iter().map(|l| p.slice(l))))
}

/// The lines of a call, as the wrappers send them: four numbers per line,
/// `[point x, point y, a, b]`, and one flag per line in `angles`. With the
/// flag 0 the line is along the direction `(a, b)` ([`Line::new`], which
/// normalises it); with 1 it is at `a` degrees from the first axis
/// ([`Line::from_angle`]) and `b` is not read. The wrappers check the
/// numbers and leave every computation on them to [`Line`], so a line is
/// built once, as a Rust caller builds it.
fn lines_of(lines: &[f64], angles: &[u8]) -> Out<Vec<Line>> {
    if lines.len() % 4 != 0 || angles.len() != lines.len() / 4 {
        return Err(Failure::range(
            "lines must hold four numbers per line (point, then direction or angle) and angles \
             one flag per line",
        ));
    }
    lines
        .chunks_exact(4)
        .zip(angles)
        .map(|(l, &angle)| {
            let point = [l[0], l[1]];
            match angle {
                0 => Line::new(point, [l[2], l[3]]),
                _ => Line::from_angle(point, l[2]),
            }
            .map_err(payload)
        })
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

/// A refusal of a RIVET input file: a value of the wrong kind (thrown as a
/// `TypeError`, raised as a Python `TypeError`) or any other [`Failure`].
#[derive(Debug, Clone, PartialEq, Eq)]
pub enum RivetFailure {
    /// [`RivetError::WrongKind`]: its message.
    Type(String),
    /// [`RivetError::Invalid`], as every binding reports a [`tda_core::Error`].
    Other(Failure),
}

fn rivet_failure(e: RivetError) -> RivetFailure {
    match e {
        RivetError::WrongKind(m) => RivetFailure::Type(m),
        RivetError::Invalid(e) => RivetFailure::Other(payload(e)),
    }
}

/// `rivetInputFlat`: the file of `text`, its UTF-8 bytes (a sequence that
/// is not UTF-8 is read as U+FFFD), as [`parse_rivet_input`] reads it.
pub fn rivet_input(text: &[u8]) -> Result<RivetInput, RivetFailure> {
    parse_rivet_input(&String::from_utf8_lossy(text)).map_err(rivet_failure)
}

/// `rivetPresentationFlat`: the minimal presentation of the module the file
/// of `text` describes ([`rivet_presentation`]) and its degree: `degree`,
/// or the file's `--homology` when `degree` is `None` (0 without it).
pub fn rivet(text: &[u8], degree: Option<i32>) -> Result<(Flat, u32), RivetFailure> {
    let degree = degree
        .map(|d| to_u32(d, "degree"))
        .transpose()
        .map_err(RivetFailure::Other)?;
    let input = rivet_input(text)?;
    let degree = degree.or(input.homology()).unwrap_or(0);
    rivet_presentation(&input, Some(degree))
        .map(|p| (flat(&p), degree))
        .map_err(rivet_failure)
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

    /// The barcodes along `lines` (see [`lines_of`]), laid out as
    /// `presentationSliceFlat`'s.
    pub fn barcodes(&self, lines: &[f64], angles: &[u8]) -> Out<Barcodes> {
        let lines = lines_of(lines, angles)?;
        Ok(Barcodes::of(
            &lines,
            self.arrangement.barcodes(&lines).into_iter(),
        ))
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
        // Along the second axis at function value 0 the square is created
        // at side length 1 and destroyed at its diagonal: given by its
        // direction (not normalised by the caller) or by its angle.
        let slice = |lines: &[f64], angles: &[u8]| {
            slices(
                &f.xs,
                &f.ys,
                &f.generators,
                &f.relations,
                &f.offsets,
                &f.rows,
                lines,
                angles,
            )
        };
        let b = slice(&[0.0, 0.0, 0.0, 3.0, 0.0, 0.0, 90.0, 0.0], &[0, 1]).unwrap();
        assert_eq!(b.offsets, vec![0, 1, 2]);
        assert_eq!(b.pairs, vec![1.0, 2f64.sqrt(), 1.0, 2f64.sqrt()]);
        assert_eq!(b.lines, vec![0.0, 0.0, 0.0, 1.0, 0.0, 0.0, 0.0, 1.0]);
        // The lines are Line::new's and Line::from_angle's.
        let b = slice(&[0.5, -1.0, 3.0, 0.5, 0.0, 0.0, 33.3, 0.0], &[0, 1]).unwrap();
        let (l0, l1) = (
            Line::new([0.5, -1.0], [3.0, 0.5]).unwrap(),
            Line::from_angle([0.0, 0.0], 33.3).unwrap(),
        );
        let direction = |l: &Line| l.direction().map(f64::to_bits);
        assert_eq!(
            b.lines[2..4]
                .iter()
                .map(|v| v.to_bits())
                .collect::<Vec<_>>(),
            direction(&l0)
        );
        assert_eq!(
            b.lines[6..8]
                .iter()
                .map(|v| v.to_bits())
                .collect::<Vec<_>>(),
            direction(&l1)
        );
        let p = Presentation::from_parts(
            f.xs.clone(),
            f.ys.clone(),
            f.generators.chunks(2).map(|c| (c[0], c[1])).collect(),
            f.relations.chunks(2).map(|c| (c[0], c[1])).collect(),
            f.offsets.clone(),
            f.rows.clone(),
        )
        .unwrap();
        let mut both = p.slice(&l0);
        both.extend(p.slice(&l1));
        assert_eq!(b.pairs, both.concat());
        for (lines, angles) in [
            (&[0.0; 3][..], &[0u8][..]),
            (&[0.0; 4], &[]),
            (&[0.0; 4], &[0, 0]),
        ] {
            assert!(slice(lines, angles).unwrap_err().range);
        }
        // A refusal of Line: a negative direction, an angle past 90.
        assert!(slice(&[0.0, 0.0, -1.0, 1.0], &[0]).unwrap_err().range);
        assert!(slice(&[0.0, 0.0, 91.0, 0.0], &[1]).unwrap_err().range);
        let e = function_rips_points(&points, 2, &function[..4], f64::INFINITY, 1).unwrap_err();
        assert!(e.range, "{e:?}");
    }

    #[test]
    fn a_rivet_file_is_read_and_refused_with_the_npm_classes() {
        let text = b"--datatype points_fn\n0 0 0 0 1\n0 0\n1 0\n1 1\n0 1\n0.5 0.5\n";
        let points = [0.0, 0.0, 1.0, 0.0, 1.0, 1.0, 0.0, 1.0, 0.5, 0.5];
        let function = [0.0, 0.0, 0.0, 0.0, 1.0];
        assert_eq!(
            rivet(text, Some(1)).unwrap(),
            (
                function_rips_points(&points, 2, &function, f64::INFINITY, 1).unwrap(),
                1
            )
        );
        // Without a degree, the file's --homology, else 0.
        assert_eq!(rivet(text, None).unwrap().1, 0);
        let homology =
            b"--datatype points_fn\n--homology 1\n0 0 0 0 1\n0 0\n1 0\n1 1\n0 1\n0.5 0.5\n";
        assert_eq!(
            rivet(homology, None).unwrap(),
            rivet(text, Some(1)).unwrap()
        );
        assert_eq!(
            rivet(homology, Some(0)).unwrap(),
            rivet(text, None).unwrap()
        );
        assert_eq!(rivet_input(text).unwrap().datatype().name(), "points_fn");
        // A token of the wrong kind is a TypeError, a wrong count a
        // RangeError, the dispatch's refusals too.
        assert_eq!(
            rivet_input(b"0 0\nx 0\n").unwrap_err(),
            RivetFailure::Type("line 2: coordinate must be a decimal number, got \"x\"".into())
        );
        assert_eq!(
            rivet(b"0 0\n1 2 3\n", Some(0)).unwrap_err(),
            RivetFailure::Other(Failure::range(
                "line 2: point must have 2 coordinates, got 3"
            ))
        );
        assert_eq!(
            rivet(b"--yreverse\n0 0\n", None).unwrap_err(),
            RivetFailure::Other(Failure::range(
                "rivet_presentation: --yreverse would reverse the distances of a Rips bifiltration"
            ))
        );
        assert!(matches!(rivet(text, Some(-1)), Err(RivetFailure::Other(f)) if f.range));
        // Bytes that are not UTF-8 are read as U+FFFD.
        assert_eq!(
            rivet_input(b"0 \xff\n").unwrap_err(),
            RivetFailure::Type(
                "line 1: coordinate must be a decimal number, got \"\u{fffd}\"".into()
            )
        );
    }

    #[test]
    fn refuses_an_arrangement_outside_the_exact_range() {
        let axis = [0., f64::from_bits(1), f64::MAX];
        let failure =
            ArrangementHandle::new(&axis, &axis, &[1, 0, 2, 0, 0, 1, 0, 2], &[], &[0], &[])
                .err()
                .unwrap();
        assert_eq!(failure,Failure::range("arrangement: the grades span too many binary orders of magnitude for exact arithmetic (more than about 2^1500 between the largest grade and the finest bit, over both axes)"));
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
            0.0, 0.0, 1.0, 1.0, 0.5, 0.2, 0.3, 1.0, 1.0, 0.0, 0.0, 1.0, 0.0, 0.7, 1.0, 0.0, 0.1,
            -0.4, 27.5, 0.0,
        ];
        let angles = [0, 0, 0, 0, 1];
        assert_eq!(
            h.barcodes(&lines, &angles).unwrap(),
            slices(
                &f.xs,
                &f.ys,
                &f.generators,
                &f.relations,
                &f.offsets,
                &f.rows,
                &lines,
                &angles
            )
            .unwrap()
        );
        assert_eq!(h.stats().len(), 6);
        assert_eq!(h.anchors().len(), 2 * h.stats()[0] as usize);
        assert!(h.barcodes(&lines[..3], &angles[..1]).is_err());
        assert!(h.barcodes(&lines, &angles[..4]).is_err());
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

#[cfg(test)]
mod argument_contracts {
    use super::*;
    fn check<T>(value: Out<T>, message: &str) {
        assert_eq!(
            value.err().expect("accepted invalid input"),
            Failure::range(message)
        );
    }

    #[test]
    fn counts_are_checked_before_allocating_a_grid() {
        for value in [
            function_rips_points(&[], -1, &[], 0., 0),
            degree_rips_points(&[], -1, 0., 0),
        ] {
            check(value, "dimension must be non-negative");
        }
        for value in [
            function_rips_matrix(&[], -1, &[], 0., 0),
            degree_rips_matrix(&[], -1, 0., 0),
        ] {
            check(value, "num_points must be non-negative");
        }
        for value in [
            function_rips_points(&[], 1, &[], 0., -1),
            function_rips_matrix(&[], 0, &[], 0., -1),
            degree_rips_points(&[], 1, 0., -1),
            degree_rips_matrix(&[], 0, 0., -1),
            bifiltration(&[], &[], &[0], &[], -1),
            multicritical(&[], &[0], &[], &[0], &[], -1),
        ] {
            check(value, "degree must be non-negative");
        }
        for value in [
            function_rips_matrix(&[0.], 2, &[], 0., 0),
            degree_rips_matrix(&[0.], 2, 0., 0),
        ] {
            check(value, "matrix must hold 2 x 2 entries, got 1");
        }
    }
    #[test]
    fn both_grid_ranges_and_both_free_maps_are_validated() {
        let grid = |x, y, xr: &[f64], yr: &[f64]| {
            coarsen(&[0.], &[0.], &[0, 0], &[], &[0], &[], x, y, xr, yr)
        };
        check(grid(-1, 1, &[], &[]), "xbins must be non-negative");
        check(grid(0, -1, &[], &[]), "ybins must be non-negative");
        check(
            grid(1, 1, &[0.], &[]),
            "xRange must hold two numbers [lo, hi]",
        );
        check(
            grid(1, 1, &[0., 1.], &[0.; 3]),
            "yRange must hold two numbers [lo, hi]",
        );
        let maps = |h: &[f64], l: &[f64], n| firep(h, &[0], &[], l, &[0], &[], n);
        check(
            maps(&[1.], &[], 0),
            "high.grades must hold two numbers per column",
        );
        check(
            maps(&[], &[1.], 0),
            "low.grades must hold two numbers per column",
        );
        check(maps(&[], &[], -1), "lowRank must be non-negative");
        let zero = maps(&[], &[], 0).unwrap();
        assert!(zero.generators.is_empty() && zero.relations.is_empty() && zero.rows.is_empty());
        assert_eq!(zero.offsets, [0]);
    }
}
