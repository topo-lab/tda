//! RIVET input data files, the input format RIVET 1.1's documentation
//! specifies, read into data ([`parse_rivet_input`]), and the minimal
//! presentation of the module a file describes ([`rivet_presentation`]).
//!
//! A file holds one of six kinds of data, its `--datatype`
//! ([`RivetDatatype`]): a point cloud (`points`, the default), a point cloud
//! with a function (`points_fn`), a metric space (`metric`), a metric space
//! with a function (`metric_fn`), a bifiltration (`bifiltration`, a simplex
//! with several grades allowed) or a chain complex of free modules (`firep`),
//! with the flags that tell RIVET how to build a bifiltration from it.
//!
//! A line that starts with `#` is a comment and a blank line is ignored. A
//! line that starts with `--` is a flag, `--name value`, the value the rest
//! of the line (none when the flag has none); a repeated flag keeps its last
//! line. Where the documentation allows commas, numbers are separated by
//! spaces or commas; the bifiltration and firep formats separate their
//! numbers by spaces only. Whitespace is JavaScript's (`\s` and `trim`: the
//! Unicode space separators, tab, vertical tab, form feed, U+FEFF and the
//! line terminators), so that a file reads the same here as in the npm and
//! Python packages, which call this code. A number is a decimal as the
//! documentation writes them (ASCII digits with optional sign, point and
//! exponent), read as the nearest double.
//!
//! A file that does not follow the documentation is refused with
//! [`RivetError::WrongKind`] (a value of the wrong kind, such as a token
//! that is not a number) or [`RivetError::Invalid`] (a wrong count, an index
//! out of range, an unknown `--datatype`), and every message names the
//! 1-based line the error is on.

use core::fmt;
use std::collections::{HashMap, HashSet};

use super::{
    degree_rips_presentation_matrix, degree_rips_presentation_points,
    function_rips_presentation_matrix, function_rips_presentation_points, minimal_presentation,
    point_function_matrix, point_function_points, Bifiltration, Firep, GradedMatrix,
    MulticriticalBifiltration, PointFunction, Presentation,
};
use crate::rips::graph::{euclidean, point};
use crate::Error;

/// Why a RIVET input file was refused.
#[derive(Clone, Debug, PartialEq, Eq)]
pub enum RivetError {
    /// A value of the wrong kind: a token that is not a number, a line
    /// without its semicolon, a flag without a name, `--datatype` without a
    /// value, `--maxdist`, `--homology`, `--xbins` or `--ybins` without a
    /// number. The npm and Python packages
    /// throw it as a `TypeError`. The message names the line.
    WrongKind(String),
    /// Any other refusal: a count that does not match, an index or a number
    /// out of range, an unknown `--datatype` or `--function`, a flag the
    /// data cannot take ([`Error::InvalidInput`]), and the refusals of the
    /// builder the file selects, size limits included ([`Error::TooLarge`]).
    /// The npm package throws it as a `RangeError`, the Python package as a
    /// `ValueError`.
    Invalid(Error),
}

impl fmt::Display for RivetError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            RivetError::WrongKind(m) => write!(f, "invalid input: {m}"),
            RivetError::Invalid(e) => e.fmt(f),
        }
    }
}

impl std::error::Error for RivetError {}

impl From<Error> for RivetError {
    fn from(e: Error) -> RivetError {
        RivetError::Invalid(e)
    }
}

impl From<RivetError> for Error {
    /// [`RivetError::WrongKind`] is an [`Error::InvalidInput`].
    fn from(e: RivetError) -> Error {
        match e {
            RivetError::WrongKind(m) => Error::InvalidInput(m),
            RivetError::Invalid(e) => e,
        }
    }
}

fn wrong_kind<T>(message: String) -> Result<T, RivetError> {
    Err(RivetError::WrongKind(message))
}

fn invalid<T>(message: String) -> Result<T, RivetError> {
    Err(RivetError::Invalid(Error::InvalidInput(message)))
}

/// The kind of data a RIVET input file holds, from its `--datatype`.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub enum RivetDatatype {
    /// `points`: a point cloud.
    Points,
    /// `points_fn`: a point cloud with a function value per point.
    PointsFn,
    /// `metric`: a finite metric space as its distance matrix.
    Metric,
    /// `metric_fn`: a metric space with a function value per point.
    MetricFn,
    /// `bifiltration`: a bifiltered simplicial complex.
    Bifiltration,
    /// `firep`: a chain complex of free bigraded modules.
    Firep,
}

const DATATYPES: [RivetDatatype; 6] = [
    RivetDatatype::Points,
    RivetDatatype::PointsFn,
    RivetDatatype::Metric,
    RivetDatatype::MetricFn,
    RivetDatatype::Bifiltration,
    RivetDatatype::Firep,
];

const DATATYPE_LIST: &str =
    "\"points\", \"points_fn\", \"metric\", \"metric_fn\", \"bifiltration\" or \"firep\"";

impl RivetDatatype {
    /// The name `--datatype` gives it: `points`, `points_fn`, `metric`,
    /// `metric_fn`, `bifiltration` or `firep`.
    pub fn name(self) -> &'static str {
        match self {
            RivetDatatype::Points => "points",
            RivetDatatype::PointsFn => "points_fn",
            RivetDatatype::Metric => "metric",
            RivetDatatype::MetricFn => "metric_fn",
            RivetDatatype::Bifiltration => "bifiltration",
            RivetDatatype::Firep => "firep",
        }
    }
}

/// One flag of a file, `--name value`.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct RivetFlag {
    /// The characters after `--` up to the first whitespace.
    pub name: String,
    /// The rest of the line, trimmed; `None` for a flag without a value.
    pub value: Option<String>,
    /// The 1-based line it is on (the last one, for a repeated flag).
    pub line: usize,
}

/// A bifiltration as a RIVET file lists it: one cell per simplex line, in
/// the file's order, every facet a cell index. With `--xreverse`
/// (`--yreverse`) the x (y) coordinate of every grade is negated (a
/// negated zero stays zero), so that the bifiltration increases.
#[derive(Clone, Debug, Default, PartialEq)]
pub struct RivetBifiltration {
    /// The dimension of each cell: its number of vertices minus one.
    pub dims: Vec<u8>,
    /// `[x, y]` for each grade: one per cell, or as `grade_offsets` says.
    pub grades: Vec<[f64; 2]>,
    /// `Some` as soon as a simplex has several grades: cell `k` has the
    /// grades `grades[grade_offsets[k]..grade_offsets[k + 1]]`.
    pub grade_offsets: Option<Vec<u32>>,
    /// CSR offsets of the facets, one more than the cells.
    pub offsets: Vec<u32>,
    /// The facets as cell indices (none for a vertex).
    pub facets: Vec<u32>,
}

/// The data of a RIVET input file, by its kind.
#[derive(Clone, Debug, PartialEq)]
pub enum RivetData {
    /// `points`: `dim` coordinates per point, row-major.
    Points {
        /// The coordinates, row-major.
        coords: Vec<f64>,
        /// Coordinates per point.
        dim: usize,
    },
    /// `points_fn`: one function value per point, and the points.
    PointsFn {
        /// One function value per point.
        values: Vec<f64>,
        /// The coordinates, row-major.
        coords: Vec<f64>,
        /// Coordinates per point.
        dim: usize,
    },
    /// `metric`: the full `n x n` distance matrix, row-major (the
    /// upper-triangular form of the file expanded).
    Metric {
        /// The matrix, row-major.
        distances: Vec<f64>,
        /// The number of points.
        n: usize,
    },
    /// `metric_fn`: one function value per point, and the distance matrix.
    MetricFn {
        /// One function value per point.
        values: Vec<f64>,
        /// The matrix, row-major.
        distances: Vec<f64>,
        /// The number of points.
        n: usize,
    },
    /// `bifiltration`: the simplices as cells.
    Bifiltration(RivetBifiltration),
    /// `firep`: the chain complex `C2 -> C1 -> C0`, the grades as the file
    /// gives them (a firep's reverse flags are kept in the flags only).
    Firep(Firep),
}

/// One RIVET input data file as [`parse_rivet_input`] read it: its flags,
/// `--maxdist` and its data. It can only be made by the parser, so that
/// [`rivet_presentation`] reads what a file can hold.
#[derive(Clone, Debug, PartialEq)]
pub struct RivetInput {
    flags: Vec<RivetFlag>,
    max_distance: f64,
    homology: Option<u32>,
    bins: [usize; 2],
    data: RivetData,
    /// A metric space's matrix rows: the 1-based line of each, and whether
    /// the file gave only the entries above the diagonal (for messages).
    matrix_lines: Vec<usize>,
    triangular: bool,
}

impl RivetInput {
    /// The kind of data, from `--datatype` (`points` when the flag is
    /// absent).
    pub fn datatype(&self) -> RivetDatatype {
        match self.data {
            RivetData::Points { .. } => RivetDatatype::Points,
            RivetData::PointsFn { .. } => RivetDatatype::PointsFn,
            RivetData::Metric { .. } => RivetDatatype::Metric,
            RivetData::MetricFn { .. } => RivetDatatype::MetricFn,
            RivetData::Bifiltration(_) => RivetDatatype::Bifiltration,
            RivetData::Firep(_) => RivetDatatype::Firep,
        }
    }

    /// Every flag of the file, in the order of their first lines.
    pub fn flags(&self) -> &[RivetFlag] {
        &self.flags
    }

    /// The flag `--name`, if the file has it.
    pub fn flag(&self, name: &str) -> Option<&RivetFlag> {
        self.flags.iter().find(|f| f.name == name)
    }

    /// `--maxdist` as a number; `+inf` when the flag is absent.
    pub fn max_distance(&self) -> f64 {
        self.max_distance
    }

    /// `--homology`, the homology degree, an integer from 0 to 254; `None`
    /// when the flag is absent.
    pub fn homology(&self) -> Option<u32> {
        self.homology
    }

    /// `[--xbins, --ybins]`, the numbers of bins RIVET coarsens onto; 0 when
    /// a flag is absent (no coarsening on that axis). A number past
    /// `usize::MAX` is `usize::MAX`.
    pub fn bins(&self) -> [usize; 2] {
        self.bins
    }

    /// The data.
    pub fn data(&self) -> &RivetData {
        &self.data
    }
}

// ---------------------------------------------------------------------------
// Tokens
// ---------------------------------------------------------------------------

/// JavaScript's whitespace and line terminators (`\s`, `String.prototype.trim`).
fn js_space(c: char) -> bool {
    matches!(
        c,
        '\t' | '\n' | '\u{b}' | '\u{c}' | '\r' | ' ' | '\u{a0}' | '\u{1680}' | '\u{2000}'
            ..='\u{200a}'
                | '\u{2028}'
                | '\u{2029}'
                | '\u{202f}'
                | '\u{205f}'
                | '\u{3000}'
                | '\u{feff}'
    )
}

fn js_trim(s: &str) -> &str {
    s.trim_matches(js_space)
}

/// The whitespace-separated tokens of a line (the bifiltration and firep
/// formats allow no commas).
fn words(text: &str) -> Vec<&str> {
    text.split(js_space).filter(|t| !t.is_empty()).collect()
}

/// A decimal number as the documentation writes them: ASCII digits, with
/// optional sign, point and exponent (`[+-]?(\d+(\.\d*)?|\.\d+)([eE][+-]?\d+)?`),
/// as the nearest double (`+inf` or `-inf` past the largest one).
fn decimal(s: &str) -> Option<f64> {
    let b = s.as_bytes();
    let digits = |mut i: usize| {
        while i < b.len() && b[i].is_ascii_digit() {
            i += 1;
        }
        i
    };
    let sign = |i: usize| usize::from(i < b.len() && (b[i] == b'+' || b[i] == b'-'));
    let mut i = sign(0);
    let integer = digits(i);
    let mut any = integer > i;
    i = integer;
    if i < b.len() && b[i] == b'.' {
        let fraction = digits(i + 1);
        any |= fraction > i + 1;
        i = fraction;
    }
    if !any {
        return None;
    }
    if i < b.len() && (b[i] == b'e' || b[i] == b'E') {
        let start = i + 1 + sign(i + 1);
        i = digits(start);
        if i == start {
            return None;
        }
    }
    if i != b.len() {
        return None;
    }
    // Every string of this form is one Rust reads, correctly rounded.
    s.parse().ok()
}

/// One data line: its 1-based number in the file and its trimmed text.
#[derive(Clone, Copy)]
struct DataLine<'a> {
    n: usize,
    text: &'a str,
}

/// One token as a finite decimal number.
fn decimal_token(token: &str, n: usize, name: &str) -> Result<f64, RivetError> {
    let Some(v) = decimal(token) else {
        return wrong_kind(format!(
            "line {n}: {name} must be a decimal number, got \"{token}\""
        ));
    };
    if !v.is_finite() {
        return invalid(format!(
            "line {n}: {name} must be a finite decimal number, got \"{token}\""
        ));
    }
    Ok(v)
}

/// One token as a non-negative integer of at most 2^53 - 1 (JavaScript's
/// safe integers): a token that is not a decimal is of the wrong kind, a
/// negative, fractional or larger one out of range.
fn whole_token(token: &str, n: usize, name: &str) -> Result<u64, RivetError> {
    let message = || format!("line {n}: {name} must be a non-negative integer, got \"{token}\"");
    let Some(v) = decimal(token) else {
        return wrong_kind(message());
    };
    if !((0.0..=9_007_199_254_740_991.0).contains(&v) && v.trunc() == v) {
        return invalid(message());
    }
    Ok(v as u64)
}

/// The numbers of a data line, separated by spaces or commas.
fn numbers(line: DataLine<'_>, name: &str) -> Result<Vec<f64>, RivetError> {
    let tokens: Vec<&str> = line
        .text
        .split(|c| js_space(c) || c == ',')
        .filter(|t| !t.is_empty())
        .collect();
    if tokens.is_empty() {
        return invalid(format!(
            "line {}: a data line must hold at least one {name}, got none",
            line.n
        ));
    }
    tokens
        .iter()
        .map(|t| decimal_token(t, line.n, name))
        .collect()
}

/// `--name value` (the text after `--`) as JavaScript's
/// `/^(\S+)(?:\s+(.*))?$/` reads it: the name up to the first whitespace,
/// the value the rest of the line trimmed (empty when there is none); `None`
/// when there is no name or the value holds a line terminator (`.` stops at
/// one).
fn flag_parts(rest: &str) -> Option<(&str, &str)> {
    let end = rest.find(js_space).unwrap_or(rest.len());
    if end == 0 {
        return None;
    }
    let value = rest[end..].trim_start_matches(js_space);
    if value.contains(['\n', '\r', '\u{2028}', '\u{2029}']) {
        return None;
    }
    Some((&rest[..end], js_trim(value)))
}

// ---------------------------------------------------------------------------
// The kinds of data
// ---------------------------------------------------------------------------

/// The cloud of the point lines; every line must have as many coordinates
/// as the first.
fn point_cloud(lines: &[DataLine<'_>]) -> Result<(Vec<f64>, usize), RivetError> {
    let mut coords = numbers(lines[0], "coordinate")?;
    let d = coords.len();
    for &line in &lines[1..] {
        let row = numbers(line, "coordinate")?;
        if row.len() != d {
            return invalid(format!(
                "line {}: point must have {d} coordinates, got {}",
                line.n,
                row.len()
            ));
        }
        coords.extend_from_slice(&row);
    }
    Ok((coords, d))
}

/// A metric space's matrix as the file gives it.
struct Matrix {
    distances: Vec<f64>,
    n: usize,
    triangular: bool,
}

/// The distance matrix of the lines, in either form the documentation
/// gives: the full matrix, one row per line, or only the entries above the
/// diagonal, line `i` holding the distances from point `i` to the points
/// after it. Both forms' first line has one number per line of the file,
/// so the second line's length tells them apart; one line alone is a full
/// 1 x 1 matrix, unless `values_count` (the number of function values) says
/// the space has two points. The upper-triangular form is expanded to the
/// full symmetric matrix.
fn distance_matrix(
    lines: &[DataLine<'_>],
    values_count: Option<usize>,
) -> Result<Matrix, RivetError> {
    let rows = lines
        .iter()
        .map(|&l| numbers(l, "distance"))
        .collect::<Result<Vec<_>, _>>()?;
    let count = rows.len();
    let entries = |k: usize| if k == 1 { "entry" } else { "entries" };
    if rows[0].len() != count {
        return invalid(format!(
            "line {}: matrix row must have {count} entries, got {}",
            lines[0].n,
            rows[0].len()
        ));
    }
    let full = if count == 1 {
        values_count != Some(2)
    } else {
        rows[1].len() == count
    };
    if full {
        for i in 1..count {
            if rows[i].len() != count {
                return invalid(format!(
                    "line {}: matrix row must have {count} entries, got {}",
                    lines[i].n,
                    rows[i].len()
                ));
            }
        }
        return Ok(Matrix {
            distances: rows.concat(),
            n: count,
            triangular: false,
        });
    }
    for i in 1..count {
        let expected = count - i;
        if rows[i].len() != expected {
            return invalid(format!(
                "line {}: matrix row must have {expected} {}, got {}",
                lines[i].n,
                entries(expected),
                rows[i].len()
            ));
        }
    }
    let n = count + 1;
    let mut distances = vec![0.0; n * n];
    for (i, row) in rows.iter().enumerate() {
        for (j, &v) in row.iter().enumerate() {
            distances[i * n + i + 1 + j] = v;
            distances[(i + 1 + j) * n + i] = v;
        }
    }
    Ok(Matrix {
        distances,
        n,
        triangular: true,
    })
}

/// One simplex line: its line number, its vertices (sorted) and its grades.
struct SimplexLine {
    n: usize,
    vertices: Vec<u64>,
    grades: Vec<f64>,
}

fn key(vertices: &[u64]) -> String {
    let mut s = String::new();
    for (i, v) in vertices.iter().enumerate() {
        if i > 0 {
            s.push(' ');
        }
        s.push_str(&v.to_string());
    }
    s
}

fn csr_end(count: usize, what: &str) -> Result<u32, RivetError> {
    #[cfg(test)]
    let count = crate::packed_tests::count(what, count);
    u32::try_from(count).map_err(|_| {
        Error::TooLarge(match what {
            "facets" | "grades" => format!("bifiltration: 2^32 {what} or more"),
            _ => format!("firep: 2^32 rows or more in {what}"),
        })
        .into()
    })
}

/// The bifiltration of the simplex lines, `vertices ; bigrades`, one
/// simplex per line with as many bigrades as it has grades. The cells keep
/// the file's order and their facets are cell indices; every facet must
/// itself be listed as a simplex, on any line of the file. No lines is the
/// empty bifiltration, as in RIVET.
fn bifiltration_of(
    data: &[DataLine<'_>],
    xreverse: bool,
    yreverse: bool,
) -> Result<RivetBifiltration, RivetError> {
    let mut simplices: Vec<SimplexLine> = Vec::with_capacity(data.len());
    let mut index_of: HashMap<Vec<u64>, u32> = HashMap::with_capacity(data.len());
    for &line in data {
        let parts: Vec<&str> = line.text.split(';').collect();
        if parts.len() != 2 {
            return wrong_kind(format!(
                "line {}: a simplex line must be \"vertices ; bigrades\", got \"{}\"",
                line.n, line.text
            ));
        }
        let mut vertices = words(parts[0])
            .iter()
            .map(|t| whole_token(t, line.n, "vertex"))
            .collect::<Result<Vec<u64>, _>>()?;
        if vertices.is_empty() {
            return invalid(format!(
                "line {}: a simplex must have at least one vertex, got none",
                line.n
            ));
        }
        if vertices.len() > 256 {
            return invalid(format!(
                "line {}: a simplex must have at most 256 vertices, got {}",
                line.n,
                vertices.len()
            ));
        }
        vertices.sort_unstable();
        if let Some(w) = vertices.windows(2).find(|w| w[0] == w[1]) {
            return invalid(format!(
                "line {}: a simplex's vertices must be distinct, got {} twice",
                line.n, w[0]
            ));
        }
        let tokens = words(parts[1]);
        if tokens.is_empty() || tokens.len() % 2 != 0 {
            return invalid(format!(
                "line {}: bigrades must be pairs \"x y\", got {} {}",
                line.n,
                tokens.len(),
                if tokens.len() == 1 {
                    "number"
                } else {
                    "numbers"
                }
            ));
        }
        let grades = tokens
            .iter()
            .map(|t| decimal_token(t, line.n, "bigrade"))
            .collect::<Result<Vec<f64>, _>>()?;
        if index_of.contains_key(&vertices) {
            return invalid(format!(
                "line {}: a simplex must be listed once, got a second line for \"{}\"",
                line.n,
                key(&vertices)
            ));
        }
        super::check_cell_count(simplices.len())?;
        index_of.insert(vertices.clone(), simplices.len() as u32);
        simplices.push(SimplexLine {
            n: line.n,
            vertices,
            grades,
        });
    }
    let count = simplices.len();
    let mut dims = Vec::with_capacity(count);
    let mut offsets = Vec::with_capacity(count + 1);
    let mut facets: Vec<u32> = Vec::new();
    offsets.push(0u32);
    let mut facet = Vec::new();
    for s in &simplices {
        // At most 256 vertices: the dimension fits.
        dims.push((s.vertices.len() - 1) as u8);
        if s.vertices.len() > 1 {
            for i in 0..s.vertices.len() {
                facet.clear();
                facet.extend(
                    s.vertices
                        .iter()
                        .enumerate()
                        .filter(|&(j, _)| j != i)
                        .map(|(_, &v)| v),
                );
                let Some(&f) = index_of.get(&facet) else {
                    return invalid(format!(
                        "line {}: the facet with vertices \"{}\" must be listed as a simplex, got \
                         no such line",
                        s.n,
                        key(&facet)
                    ));
                };
                facets.push(f);
            }
        }
        offsets.push(csr_end(facets.len(), "facets")?);
    }
    let multicritical = simplices.iter().any(|s| s.grades.len() > 2);
    let mut grades = Vec::new();
    let mut grade_offsets = multicritical.then(|| {
        let mut o = Vec::with_capacity(count + 1);
        o.push(0u32);
        o
    });
    for s in &simplices {
        for g in s.grades.chunks_exact(2) {
            // A negated zero stays zero (and -0 stays -0).
            let x = if xreverse && g[0] != 0.0 { -g[0] } else { g[0] };
            let y = if yreverse && g[1] != 0.0 { -g[1] } else { g[1] };
            grades.push([x, y]);
        }
        if let Some(o) = grade_offsets.as_mut() {
            o.push(csr_end(grades.len(), "grades")?);
        }
    }
    Ok(RivetBifiltration {
        dims,
        grades,
        grade_offsets,
        offsets,
        facets,
    })
}

/// One map of a firep: a generator line per column, `x y ; row indices`,
/// every row below `rank` (the rank of `what`, the target).
fn firep_matrix(lines: &[DataLine<'_>], rank: u64, what: &str) -> Result<GradedMatrix, RivetError> {
    let mut m = GradedMatrix {
        grades: Vec::with_capacity(lines.len()),
        offsets: Vec::with_capacity(lines.len() + 1),
        rows: Vec::new(),
    };
    m.offsets.push(0);
    for &line in lines {
        let parts: Vec<&str> = line.text.split(';').collect();
        if parts.len() != 2 {
            return wrong_kind(format!(
                "line {}: a generator line must be \"x y ; row indices\", got \"{}\"",
                line.n, line.text
            ));
        }
        let bigrade = words(parts[0]);
        if bigrade.len() != 2 {
            return invalid(format!(
                "line {}: a generator's bigrade must be 2 numbers \"x y\", got {}",
                line.n,
                bigrade.len()
            ));
        }
        m.grades.push([
            decimal_token(bigrade[0], line.n, "bigrade")?,
            decimal_token(bigrade[1], line.n, "bigrade")?,
        ]);
        for token in words(parts[1]) {
            let row = whole_token(token, line.n, "row index")?;
            if row >= rank {
                return invalid(format!(
                    "line {}: row index must be below {rank} (the rank of {what}), got {row}",
                    line.n
                ));
            }
            // Below a rank of at most 2^32 - 1 (firep_of).
            m.rows.push(row as u32);
        }
        m.offsets.push(csr_end(m.rows.len(), what)?);
    }
    Ok(m)
}

/// The chain complex `C2 -> C1 -> C0` of the lines: the ranks `t s r` on
/// the first line, then `t` generator lines for C2 and `s` for C1, the rows
/// of a C2 column indexing C1 and those of a C1 column indexing C0, from 0.
fn firep_of(data: &[DataLine<'_>], eof: usize) -> Result<Firep, RivetError> {
    let Some(&first) = data.first() else {
        return invalid(format!(
            "line {eof}: firep must list the ranks \"t s r\", got none"
        ));
    };
    let ranks = words(first.text);
    if ranks.len() != 3 {
        return invalid(format!(
            "line {}: the firep ranks must be 3 numbers \"t s r\", got {}",
            first.n,
            ranks.len()
        ));
    }
    let t = whole_token(ranks[0], first.n, "rank")?;
    let s = whole_token(ranks[1], first.n, "rank")?;
    let r = whole_token(ranks[2], first.n, "rank")?;
    // Added as doubles, as the npm package added them: the count in the
    // message is that double.
    let expected = (1.0 + t as f64) + s as f64;
    let lines = data.len() as f64;
    if lines < expected {
        return invalid(format!(
            "line {}: firep must have {expected} data lines (the ranks, {t} of C2 and {s} of C1), \
             got {}",
            first.n,
            data.len()
        ));
    }
    let end = expected as usize;
    if lines > expected {
        return invalid(format!(
            "line {}: firep must have {expected} data lines (the ranks, {t} of C2 and {s} of C1), \
             got an extra line",
            data[end].n
        ));
    }
    // t and s are below the number of lines; r alone is not bounded by them.
    if r > u64::from(u32::MAX) {
        return Err(Error::TooLarge(format!(
            "line {}: the rank of C0 is {r}; at most {} is supported",
            first.n,
            u32::MAX
        ))
        .into());
    }
    let t = t as usize;
    Ok(Firep {
        high: firep_matrix(&data[1..1 + t], s, "C1")?,
        low: firep_matrix(&data[1 + t..end], r, "C0")?,
        low_rank: r as usize,
    })
}

/// Reads the text of a RIVET input data file into a [`RivetInput`]. The
/// six kinds of file of RIVET 1.1 are read: `points`, `points_fn`,
/// `metric`, `metric_fn`, `bifiltration` (multicritical allowed) and
/// `firep`; `--datatype` selects the kind, `points` when the flag is
/// absent. A distance matrix is read in either of the two forms the
/// documentation gives, and the upper-triangular one is expanded to the
/// full symmetric matrix. A bifiltration keeps the file's simplex order,
/// and every facet must itself be listed as a simplex, on any line of the
/// file (a file with no simplex is the empty bifiltration, as in RIVET);
/// with `--xreverse` (`--yreverse`) the x (y) coordinate of every grade is
/// negated, so that the result is an increasing bifiltration. The grades of
/// a firep are as the file gives them; a firep's reverse flags are kept in
/// the flags only. `--maxdist` must be a decimal number, `--homology` an
/// integer from 0 to 254 and `--xbins` and `--ybins` non-negative integers
/// ([`RivetInput::homology`], [`RivetInput::bins`]).
///
/// The rules and the messages are those of the npm package's
/// `parseRivetInput` and the Python package's `parse_rivet_input`, which
/// call this function. A refusal names the 1-based line it is on.
///
/// ```
/// use topolab_tda::two_parameter::{parse_rivet_input, rivet_presentation, RivetData};
///
/// // RIVET's FIRep example: a triangle's boundary at (0, 0), filled in at
/// // (1, 0) and at (0, 1).
/// let text = "--datatype firep\n2 3 3\n1 0 ; 0 1 2\n0 1 ; 0 1 2\n0 0 ; 1 2\n0 0 ; 0 2\n0 0 ; 0 1\n";
/// let input = parse_rivet_input(text)?;
/// assert_eq!(input.datatype().name(), "firep");
/// let RivetData::Firep(firep) = input.data() else { unreachable!() };
/// assert_eq!(firep.low_rank, 3);
///
/// // The module: one generator at (0, 0), set to zero at (1, 0) and at
/// // (0, 1) (relations are ordered by y, then x).
/// let p = rivet_presentation(&input, None)?;
/// assert_eq!(p.generator_grades(), vec![[0.0, 0.0]]);
/// assert_eq!(p.relation_grades(), vec![[1.0, 0.0], [0.0, 1.0]]);
/// # Ok::<(), topolab_tda::two_parameter::RivetError>(())
/// ```
pub fn parse_rivet_input(text: &str) -> Result<RivetInput, RivetError> {
    let lines: Vec<&str> = text.split('\n').collect();
    let eof = 1.max(lines.len() - usize::from(lines.last() == Some(&"")));
    let mut flags: Vec<RivetFlag> = Vec::new();
    let mut flag_index: HashMap<&str, usize> = HashMap::new();
    let mut data: Vec<DataLine<'_>> = Vec::new();
    for (i, raw) in lines.iter().enumerate() {
        let t = js_trim(raw);
        if t.is_empty() || t.starts_with('#') {
            continue;
        }
        if let Some(rest) = t.strip_prefix("--") {
            let Some((name, value)) = flag_parts(rest) else {
                return wrong_kind(format!(
                    "line {}: a flag must have a name after \"--\", got \"{t}\"",
                    i + 1
                ));
            };
            let value = (!value.is_empty()).then(|| value.to_string());
            match flag_index.get(name) {
                Some(&k) => {
                    flags[k].value = value;
                    flags[k].line = i + 1;
                }
                None => {
                    flag_index.insert(name, flags.len());
                    flags.push(RivetFlag {
                        name: name.to_string(),
                        value,
                        line: i + 1,
                    });
                }
            }
            continue;
        }
        data.push(DataLine { n: i + 1, text: t });
    }
    let flag = |name: &str| flag_index.get(name).map(|&k| &flags[k]);
    let datatype = match flag("datatype") {
        None => RivetDatatype::Points,
        Some(RivetFlag {
            value: None, line, ..
        }) => {
            return wrong_kind(format!(
                "line {line}: --datatype must be followed by one of {DATATYPE_LIST}, got no value"
            ))
        }
        Some(RivetFlag {
            value: Some(v),
            line,
            ..
        }) => match DATATYPES.iter().find(|d| d.name() == v.as_str()) {
            Some(&d) => d,
            None => {
                return invalid(format!(
                    "line {line}: --datatype must be one of {DATATYPE_LIST}, got \"{v}\""
                ))
            }
        },
    };
    let max_distance = match flag("maxdist") {
        None => f64::INFINITY,
        Some(f) => match f.value.as_deref().and_then(decimal) {
            Some(v) => v,
            None => {
                let got = match &f.value {
                    None => "no value".to_string(),
                    Some(v) => format!("\"{v}\""),
                };
                return wrong_kind(format!(
                    "line {}: --maxdist must be a decimal number, got {got}",
                    f.line
                ));
            }
        },
    };
    let homology = homology_flag(flag("homology"))?;
    let bins = [bins_flag(flag("xbins"))?, bins_flag(flag("ybins"))?];
    let mut matrix_lines = Vec::new();
    let mut triangular = false;
    let data = match datatype {
        RivetDatatype::Points => {
            if data.is_empty() {
                return invalid(format!(
                    "line {eof}: points must list at least one point, got none"
                ));
            }
            let (coords, dim) = point_cloud(&data)?;
            RivetData::Points { coords, dim }
        }
        RivetDatatype::PointsFn => {
            if data.is_empty() {
                return invalid(format!(
                    "line {eof}: points_fn must list the function values and the points, got none"
                ));
            }
            let values = numbers(data[0], "function value")?;
            if values.len() != data.len() - 1 {
                return invalid(format!(
                    "line {}: values must have one value per point ({}), got length {}",
                    data[0].n,
                    data.len() - 1,
                    values.len()
                ));
            }
            let (coords, dim) = point_cloud(&data[1..])?;
            RivetData::PointsFn {
                values,
                coords,
                dim,
            }
        }
        RivetDatatype::Metric => {
            if data.is_empty() {
                return invalid(format!(
                    "line {eof}: metric must list a distance matrix, got none"
                ));
            }
            let m = distance_matrix(&data, None)?;
            matrix_lines = data.iter().map(|l| l.n).collect();
            triangular = m.triangular;
            RivetData::Metric {
                distances: m.distances,
                n: m.n,
            }
        }
        RivetDatatype::MetricFn => {
            if data.is_empty() {
                return invalid(format!(
                    "line {eof}: metric_fn must list the function values and the distance \
                     matrix, got none"
                ));
            }
            let values = numbers(data[0], "function value")?;
            if data.len() == 1 {
                return invalid(format!(
                    "line {eof}: metric_fn must list a distance matrix after the function \
                     values, got none"
                ));
            }
            let m = distance_matrix(&data[1..], Some(values.len()))?;
            if values.len() != m.n {
                return invalid(format!(
                    "line {}: values must have one value per point ({}), got length {}",
                    data[0].n,
                    m.n,
                    values.len()
                ));
            }
            matrix_lines = data[1..].iter().map(|l| l.n).collect();
            triangular = m.triangular;
            RivetData::MetricFn {
                values,
                distances: m.distances,
                n: m.n,
            }
        }
        RivetDatatype::Bifiltration => RivetData::Bifiltration(bifiltration_of(
            &data,
            flag("xreverse").is_some(),
            flag("yreverse").is_some(),
        )?),
        RivetDatatype::Firep => RivetData::Firep(firep_of(&data, eof)?),
    };
    Ok(RivetInput {
        flags,
        max_distance,
        homology,
        bins,
        data,
        matrix_lines,
        triangular,
    })
}

/// `--homology`: an integer from 0 to 254, the range of the presentation
/// functions' degree; `None` when the flag is absent.
fn homology_flag(flag: Option<&RivetFlag>) -> Result<Option<u32>, RivetError> {
    let Some(f) = flag else {
        return Ok(None);
    };
    let message = |got: String| {
        format!(
            "line {}: --homology must be an integer from 0 to 254, got {got}",
            f.line
        )
    };
    let Some(v) = f.value.as_deref() else {
        return wrong_kind(message("no value".into()));
    };
    match decimal(v) {
        None => wrong_kind(message(format!("\"{v}\""))),
        Some(d) if (0.0..=254.0).contains(&d) && d.trunc() == d => Ok(Some(d as u32)),
        Some(_) => invalid(message(format!("\"{v}\""))),
    }
}

/// `--xbins` or `--ybins`: a non-negative integer; 0 when the flag is
/// absent. A number past `usize::MAX` (on a 32-bit target) is `usize::MAX`:
/// no axis has that many distinct grades.
fn bins_flag(flag: Option<&RivetFlag>) -> Result<usize, RivetError> {
    let Some(f) = flag else {
        return Ok(0);
    };
    let Some(v) = f.value.as_deref() else {
        return wrong_kind(format!(
            "line {}: --{} must be a non-negative integer, got no value",
            f.line, f.name
        ));
    };
    let bins = whole_token(v, f.line, &format!("--{}", f.name))?;
    Ok(usize::try_from(bins).unwrap_or(usize::MAX))
}

// ---------------------------------------------------------------------------
// The module of a file
// ---------------------------------------------------------------------------

const FUNCTION_FORMS: &str = "\"user\", \"balldensity[r]\", \"gaussian[σ]\" or \
                              \"eccentricity[p]\" (the brackets may be empty)";

/// `--function`: the file's values, or a built-in function with its
/// parameter (`None`: RIVET's default).
enum FunctionFlag {
    User,
    BuiltIn(PointFunction, Option<f64>),
}

/// `--function name[parameter]` as JavaScript's
/// `/^([a-z]+)\[\s*([^\]]*?)\s*\]$/` reads it, or `user`.
fn function_flag(flag: Option<&RivetFlag>) -> Result<Option<FunctionFlag>, RivetError> {
    let Some(flag) = flag else {
        return Ok(None);
    };
    let refuse = || {
        let got = match &flag.value {
            None => "no value".to_string(),
            Some(v) => format!("\"{v}\""),
        };
        invalid(format!(
            "rivet_presentation: --function must be {FUNCTION_FORMS}, got {got}"
        ))
    };
    let Some(value) = flag.value.as_deref() else {
        return refuse();
    };
    if value == "user" {
        return Ok(Some(FunctionFlag::User));
    }
    let Some((name, inner)) = value
        .split_once('[')
        .and_then(|(name, rest)| Some((name, rest.strip_suffix(']')?)))
    else {
        return refuse();
    };
    if inner.contains(']') {
        return refuse();
    }
    let function = match name {
        "balldensity" => PointFunction::BallDensity,
        "gaussian" => PointFunction::Gaussian,
        "eccentricity" => PointFunction::Eccentricity,
        _ => return refuse(),
    };
    let parameter = js_trim(inner);
    if parameter.is_empty() {
        return Ok(Some(FunctionFlag::BuiltIn(function, None)));
    }
    match decimal(parameter) {
        Some(p) => Ok(Some(FunctionFlag::BuiltIn(function, Some(p)))),
        None => refuse(),
    }
}

/// The values negated, so that the filtration is by decreasing value (no
/// `-0`).
fn negated(values: &[f64]) -> Vec<f64> {
    values
        .iter()
        .map(|&v| if v == 0.0 { 0.0 } else { -v })
        .collect()
}

/// The points or the metric space of a file whose data is one.
enum Space<'a> {
    Points(&'a [f64], usize),
    Matrix(&'a [f64], usize),
}

impl Space<'_> {
    fn function(&self, f: PointFunction, parameter: Option<f64>) -> Result<Vec<f64>, Error> {
        match *self {
            Space::Points(coords, dim) => point_function_points(coords, dim, f, parameter),
            Space::Matrix(distances, n) => point_function_matrix(distances, n, f, parameter),
        }
    }

    fn function_rips(
        &self,
        values: &[f64],
        threshold: f64,
        degree: u32,
    ) -> Result<Presentation, Error> {
        match *self {
            Space::Points(coords, dim) => {
                function_rips_presentation_points(coords, dim, values, threshold, degree)
            }
            Space::Matrix(distances, n) => {
                function_rips_presentation_matrix(distances, n, values, threshold, degree)
            }
        }
    }

    fn degree_rips(&self, threshold: f64, degree: u32) -> Result<Presentation, Error> {
        match *self {
            Space::Points(coords, dim) => {
                degree_rips_presentation_points(coords, dim, threshold, degree)
            }
            Space::Matrix(distances, n) => {
                degree_rips_presentation_matrix(distances, n, threshold, degree)
            }
        }
    }
}

impl RivetInput {
    /// Refuses a negative entry of a metric space's matrix, the strict
    /// lower triangle first, then the rest, naming the line it is on.
    fn check_distances(&self, distances: &[f64], n: usize) -> Result<(), RivetError> {
        let line = |i: usize, j: usize| {
            if self.triangular {
                self.matrix_lines[i.min(j)]
            } else {
                self.matrix_lines[i]
            }
        };
        let lower = (1..n).flat_map(|i| (0..i).map(move |j| (i, j)));
        let rest = (0..n).flat_map(|i| (i..n).map(move |j| (i, j)));
        for (i, j) in lower.chain(rest) {
            // Finite, as the parser reads them.
            let x = distances[i * n + j];
            if x < 0.0 {
                return invalid(format!(
                    "line {}: distance must be non-negative, got {x}",
                    line(i, j)
                ));
            }
        }
        Ok(())
    }

    /// `--maxdist`, refused when negative.
    fn threshold(&self) -> Result<f64, RivetError> {
        // A decimal, so not NaN.
        let t = self.max_distance;
        if t < 0.0 {
            let line = self.flag("maxdist").map_or(0, |f| f.line);
            return invalid(format!(
                "line {line}: --maxdist must be non-negative, got {t}"
            ));
        }
        Ok(t)
    }
}

/// One axis of the grades of a file's bifiltration, as RIVET's bins read
/// it: the least and the greatest value, and whether there are more than
/// `bins` distinct values (RIVET leaves an axis with at most `bins` distinct
/// grades as it is). Nothing is kept when `bins` is 0.
struct Axis {
    bins: usize,
    lo: f64,
    hi: f64,
    distinct: HashSet<u64>,
    more: bool,
}

impl Axis {
    fn new(bins: usize) -> Axis {
        Axis {
            bins,
            lo: f64::INFINITY,
            hi: f64::NEG_INFINITY,
            distinct: HashSet::new(),
            more: false,
        }
    }

    fn add(&mut self, v: f64) {
        if self.bins == 0 {
            return;
        }
        // -0 is 0.
        let v = v + 0.0;
        self.lo = self.lo.min(v);
        self.hi = self.hi.max(v);
        if !self.more && self.distinct.insert(v.to_bits()) && self.distinct.len() > self.bins {
            self.more = true;
            self.distinct = HashSet::new();
        }
    }

    /// `(bins, [lo, hi])` when the axis is coarsened.
    fn grid(&self) -> Option<(usize, [f64; 2])> {
        self.more.then_some((self.bins, [self.lo, self.hi]))
    }
}

impl Space<'_> {
    /// The grades of the Rips bifiltration on both axes: the function
    /// values, or minus the degrees `0 ..= the largest degree` without
    /// them, and 0 and the length of every edge up to `threshold`. The
    /// distances are the builders', bit for bit.
    fn axes(&self, function: Option<&[f64]>, threshold: f64, x: &mut Axis, y: &mut Axis) {
        let n = match *self {
            Space::Points(coords, dim) => coords.len() / dim,
            Space::Matrix(_, n) => n,
        };
        let mut degrees = vec![0usize; n];
        y.add(0.0);
        if y.bins != 0 || (function.is_none() && x.bins != 0) {
            for u in 1..n {
                for v in 0..u {
                    let d = match *self {
                        Space::Points(coords, dim) => {
                            euclidean(point(coords, dim, v), point(coords, dim, u))
                        }
                        Space::Matrix(distances, n) => distances[u * n + v],
                    };
                    if d <= threshold {
                        y.add(d);
                        degrees[u] += 1;
                        degrees[v] += 1;
                    }
                }
            }
        }
        match function {
            Some(values) => values.iter().for_each(|&v| x.add(v)),
            None => {
                let top = degrees.iter().copied().max().unwrap_or(0);
                (0..=top).for_each(|k| x.add(0.0 - k as f64));
            }
        }
    }
}

/// The minimal presentation of the homology of the module the file
/// describes, over Z/2, in degree `degree`, or the file's `--homology` when
/// `degree` is `None` (0 without it), as RIVET's `-H` on the command line
/// overrides the file. The module is built as RIVET 1.1 builds it:
///
/// * A point cloud or a metric space with function values (`points_fn`,
///   `metric_fn`) gives the function-Rips bifiltration
///   ([`function_rips_presentation_points`]); `--xreverse` filters by
///   decreasing value (the values negated), and `--bifil degree` gives the
///   degree-Rips bifiltration instead.
/// * Without function values (`points`, `metric`) it is the degree-Rips
///   bifiltration ([`degree_rips_presentation_points`], whose first
///   coordinate is minus the degree); `--bifil function` gives the
///   function-Rips bifiltration of `balldensity[]`, by decreasing value.
/// * `--function balldensity[r]`, `gaussian[σ]` or `eccentricity[p]`
///   computes the function on the points or the metric space
///   ([`point_function_points`]; values in the file are not used) and gives
///   its function-Rips bifiltration by decreasing value, whatever `--bifil`
///   or `--xreverse` say. Empty brackets take RIVET's defaults.
/// * A bifiltration gives its module ([`Bifiltration`] or
///   [`MulticriticalBifiltration`]; no simplices, the zero module), a FIRep
///   the homology at its middle ([`minimal_presentation`]; the degree plays
///   no part).
///
/// Rips bifiltrations go up to `--maxdist`, which must then be
/// non-negative, and a metric space's distances must be non-negative.
/// `--function user` on a file without function values, a `--function` of
/// another form, and `--yreverse` on a Rips bifiltration are refused
/// ([`RivetError::Invalid`]), as is anything the builder refuses.
///
/// `--xbins` and `--ybins` coarsen the module as RIVET does: on an axis
/// with `b` bins whose bifiltration has more than `b` distinct grades
/// (every cell's, before the module is computed), the grid is the `b`
/// values `lo + k (hi - lo) / b`, `k = 1 ..= b`, from the least grade `lo`
/// to the greatest `hi` of the bifiltration on that axis, and every grade
/// is rounded up to it ([`Presentation::coarsen_bins`]'s rounding: a grade
/// equal to a grid value in decimal is rounded to that value). An axis
/// with 0 bins or at most `b` distinct grades is left as it is. The grades
/// of a Rips bifiltration are the function values, or minus the degrees
/// from the largest degree to 0, and 0 and the length of every edge up to
/// `--maxdist`; those of a bifiltration every grade of every cell, of a
/// FIRep the grades of its generators.
///
/// ```
/// use topolab_tda::two_parameter::{parse_rivet_input, rivet_presentation};
///
/// // Four corners of a unit square with function values, RIVET's points_fn.
/// let text = "--datatype points_fn\n0 0 0 0\n0 0\n1 0\n1 1\n0 1\n";
/// let p = rivet_presentation(&parse_rivet_input(text)?, Some(1))?;
/// // One loop, created at (0, 1) and filled in at (0, √2).
/// assert_eq!(p.generator_grades(), vec![[0.0, 1.0]]);
/// assert_eq!(p.relation_grades(), vec![[0.0, 2f64.sqrt()]]);
///
/// // The same file asking for degree 1 and two bins on the distance axis:
/// // the grid √2 / 2, √2 over [0, √2], and the loop is gone.
/// let text = "--datatype points_fn\n--homology 1\n--ybins 2\n0 0 0 0\n0 0\n1 0\n1 1\n0 1\n";
/// let p = rivet_presentation(&parse_rivet_input(text)?, None)?;
/// assert_eq!(p.num_generators(), 0);
/// # Ok::<(), topolab_tda::two_parameter::RivetError>(())
/// ```
pub fn rivet_presentation(
    input: &RivetInput,
    degree: Option<u32>,
) -> Result<Presentation, RivetError> {
    let degree = degree.or(input.homology).unwrap_or(0);
    let mut x = Axis::new(input.bins[0]);
    let mut y = Axis::new(input.bins[1]);
    let space = match &input.data {
        RivetData::Points { coords, dim } | RivetData::PointsFn { coords, dim, .. } => {
            Space::Points(coords, *dim)
        }
        RivetData::Metric { distances, n } | RivetData::MetricFn { distances, n, .. } => {
            Space::Matrix(distances, *n)
        }
        RivetData::Bifiltration(b) => {
            for g in &b.grades {
                x.add(g[0]);
                y.add(g[1]);
            }
            let p = match &b.grade_offsets {
                Some(grade_offsets) => MulticriticalBifiltration::new(
                    b.dims.clone(),
                    grade_offsets.clone(),
                    b.grades.clone(),
                    b.offsets.clone(),
                    b.facets.clone(),
                )?
                .minimal_presentation(degree)?,
                None => Bifiltration::new(
                    b.dims.clone(),
                    b.grades.clone(),
                    b.offsets.clone(),
                    b.facets.clone(),
                )?
                .minimal_presentation(degree)?,
            };
            return p
                .coarsen_uniform(x.grid(), y.grid())
                .map_err(RivetError::from);
        }
        RivetData::Firep(f) => {
            for g in f.high.grades.iter().chain(&f.low.grades) {
                x.add(g[0]);
                y.add(g[1]);
            }
            let p = minimal_presentation(f)?;
            return p
                .coarsen_uniform(x.grid(), y.grid())
                .map_err(RivetError::from);
        }
    };
    let function = function_flag(input.flag("function"))?;
    if input.flag("yreverse").is_some() {
        return invalid(
            "rivet_presentation: --yreverse would reverse the distances of a Rips bifiltration"
                .into(),
        );
    }
    let bifil = input.flag("bifil").and_then(|f| f.value.as_deref());
    let values = match &input.data {
        RivetData::PointsFn { values, .. } | RivetData::MetricFn { values, .. } => Some(values),
        _ => None,
    };
    let built_in = match (function, values) {
        (Some(FunctionFlag::BuiltIn(f, parameter)), _) => Some((f, parameter)),
        (Some(FunctionFlag::User), None) => {
            return invalid(format!(
                "rivet_presentation: --function user needs function values in the file \
                 (--datatype {}_fn)",
                input.datatype().name()
            ))
        }
        (None, None) if bifil == Some("function") => Some((PointFunction::BallDensity, None)),
        _ => None,
    };
    if let Space::Matrix(distances, n) = space {
        input.check_distances(distances, n)?;
    }
    // The function of a function-Rips bifiltration; none for degree-Rips.
    let function = match (built_in, values) {
        (Some((f, parameter)), _) => Some(negated(&space.function(f, parameter)?)),
        (None, Some(values)) if bifil != Some("degree") => {
            Some(if input.flag("xreverse").is_some() {
                negated(values)
            } else {
                values.clone()
            })
        }
        _ => None,
    };
    let threshold = input.threshold()?;
    let p = match &function {
        Some(values) => space.function_rips(values, threshold, degree)?,
        None => space.degree_rips(threshold, degree)?,
    };
    if input.bins == [0, 0] {
        return Ok(p);
    }
    space.axes(function.as_deref(), threshold, &mut x, &mut y);
    p.coarsen_uniform(x.grid(), y.grid())
        .map_err(RivetError::from)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::two_parameter::{
        degree_rips_presentation_points, function_rips_presentation_points,
    };

    #[test]
    fn rivet_contracts_propagate_chain_and_builder_refusals() {
        let mut input = parse_rivet_input(BIFILTRATION).unwrap();
        // One cell in each of dimensions 0,1,2. Each differential
        // is the identity, so their composite is nonzero over F2.
        for (grade_offsets, cause) in [
            (Some(vec![]), "grade offsets"),
            (Some(vec![0, 1, 2, 3]), "composition"),
            (None, "composition"),
        ] {
            input.data = RivetData::Bifiltration(RivetBifiltration {
                dims: vec![0, 1, 2],
                grades: vec![[0., 0.]; 3],
                grade_offsets,
                offsets: vec![0, 0, 1, 2],
                facets: vec![0, 1],
            });
            assert!(
                matches!(rivet_presentation(&input,Some(1)),Err(RivetError::Invalid(Error::InvalidInput(m))) if m.contains(cause))
            );
        }
        let mut points = parse_rivet_input(POINTS).unwrap();
        for data in [
            RivetData::Points {
                coords: vec![0., f64::NAN],
                dim: 1,
            },
            RivetData::PointsFn {
                coords: vec![0., f64::NAN],
                dim: 1,
                values: vec![0., 1.],
            },
        ] {
            points.data = data;
            for d in [0, 3] {
                assert!(
                    matches!(rivet_presentation(&points,Some(d)),Err(RivetError::Invalid(Error::InvalidInput(m))) if m.contains("not finite"))
                );
            }
        }
    }

    #[test]
    #[cfg(target_pointer_width = "64")]
    fn rivet_packing_contracts() {
        use crate::packed_tests::with_prefix;
        for (text, table, entries, diagnostic) in [
            (BIFILTRATION, "cells", 10, "bifiltration: 4294967295 cells"),
            (
                BIFILTRATION,
                "facets",
                13,
                "bifiltration: 2^32 facets or more",
            ),
            (
                BIFILTRATION,
                "grades",
                11,
                "bifiltration: 2^32 grades or more",
            ),
            (FIREP, "C1", 6, "firep: 2^32 rows or more in C1"),
            (FIREP, "C0", 6, "firep: 2^32 rows or more in C0"),
        ] {
            let end = u32::MAX as usize;
            // A cell's index is checked before insertion. All the other
            // checks are on the end offset just after the append.
            let run = || parse_rivet_input(text);
            with_prefix(table, end - entries, run).unwrap();
            let refusal = with_prefix(table, end - entries + 1, run).unwrap_err();
            assert_eq!(
                refusal.to_string(),
                RivetError::Invalid(Error::TooLarge(diagnostic.into())).to_string()
            );
            run().unwrap();
        }
    }

    #[test]
    fn rivet_datatype_contracts() {
        for (text, kind) in [
            (METRIC_FN, RivetDatatype::MetricFn),
            (BIFILTRATION, RivetDatatype::Bifiltration),
            (FIREP, RivetDatatype::Firep),
        ] {
            assert_eq!(parse(text).datatype(), kind);
        }
        assert_eq!(csr_end(u32::MAX as usize, "facets").unwrap(), u32::MAX);
        for max in [u32::MAX as usize, usize::MAX] {
            let Some(too_many) = max.checked_add(1) else {
                assert_eq!(max, usize::MAX);
                continue;
            };
            for what in ["facets", "grades", "high"] {
                let m = csr_end(too_many, what).unwrap_err().to_string();
                assert!(m.contains("2^32") && m.contains(what));
            }
        }
        let input = parse("--datatype points\n--function eccentricity[]\n0 0\n1 0\n");
        let explicit = parse("--datatype points\n--function eccentricity[1]\n0 0\n1 0\n");
        assert_eq!(
            rivet_presentation(&input, Some(0)).unwrap(),
            rivet_presentation(&explicit, Some(0)).unwrap()
        );
    }

    fn parse(text: &str) -> RivetInput {
        parse_rivet_input(text).expect("RIVET fixture should parse")
    }

    /// The refusal of `text`: whether it is of the wrong kind, and its
    /// message.
    fn refusal(text: &str) -> (bool, String) {
        let e = parse_rivet_input(text).expect_err("a malformed RIVET fixture was accepted");
        refusal_message(&e).expect("expected an invalid input or a syntax error")
    }

    // Do not conflate capacity refusals with malformed files, even
    // though both are RangeError in the JavaScript package.
    fn refusal_message(e: &RivetError) -> Option<(bool, String)> {
        match e {
            RivetError::WrongKind(m) => Some((true, m.clone())),
            RivetError::Invalid(Error::InvalidInput(m)) => Some((false, m.clone())),
            RivetError::Invalid(Error::TooLarge(_)) => None,
        }
    }

    fn bifiltration_data(r: &RivetInput) -> Option<&RivetBifiltration> {
        if let RivetData::Bifiltration(b) = r.data() {
            Some(b)
        } else {
            None
        }
    }

    fn firep_data(r: &RivetInput) -> Option<&Firep> {
        if let RivetData::Firep(f) = r.data() {
            Some(f)
        } else {
            None
        }
    }

    fn flags(r: &RivetInput) -> Vec<(&str, Option<&str>)> {
        r.flags()
            .iter()
            .map(|f| (f.name.as_str(), f.value.as_deref()))
            .collect()
    }

    // The examples of RIVET 1.1's input data documentation.

    const POINTS: &str = "#the following flag is optional, because \"points\" is the default value of datatype\n#however, it is not a bad idea to include the flag for readability\n--datatype points\n\n        #optional flags\n--maxdist 0.5\n\n#data\n0,0\n1.1,2\n-2,3\n";

    const POINTS_FN: &str = "#required flag (can be given instead on the command line)\n--datatype points_fn\n\n        #optional flags\n--xlabel birth time\n--xreverse\n\n        #function\n        3,0.5,4\n\n#data\n0,0\n1.1,2\n-2,3\n";

    const METRIC_FULL: &str = "#required flag:\n--datatype metric\n\n        #optional flags:\n--xlabel birth time\n--ylabel geodesic distance\n\n# distance matrix (symmetric matrix, with zeros on the diagonal)\n0,2,3.2\n2,0,1.25\n3.2,1.25,0\n";

    const METRIC_FN: &str = "#required flag:\n--datatype metric_fn\n\n        #optional flags:\n--xlabel birth time\n--ylabel geodesic distance\n\n#function values\n1,1.1,-2\n# distance matrix, given in upper triangular format\n2,3.2\n1.25\n";

    const BIFILTRATION: &str = "--datatype bifiltration\n--xlabel time of appearance\n--ylabel network distance\n\n#data\n0 ; 0 0\n1 ; 0 0\n2 ; 0 0\n3 ; 0 0\n0 1 ; 0 0\n0 2 ; 0 0\n1 2 ; 0 0\n0 1 2 ; 0 1 1 0\n1 3 ; 1 1\n2 3 ; 1 1\n";

    const FIREP: &str = "--datatype firep\n--xlabel parameter 1\n--ylabel parameter 2\n\n# data\n2 3 3\n1 0 ; 0 1 2\n0 1 ; 0 1 2\n0 0 ; 1 2\n0 0 ; 0 2\n0 0 ; 0 1\n";

    #[test]
    fn the_points_example() {
        let r = parse(POINTS);
        assert_eq!(r.datatype(), RivetDatatype::Points);
        assert_eq!(
            flags(&r),
            [("datatype", Some("points")), ("maxdist", Some("0.5"))]
        );
        assert_eq!(r.max_distance(), 0.5);
        assert_eq!(
            r.data(),
            &RivetData::Points {
                coords: vec![0.0, 0.0, 1.1, 2.0, -2.0, 3.0],
                dim: 2
            }
        );
        // Without --datatype a file is points.
        let r = parse("0 0 0\n1 1 1\n");
        assert_eq!(r.datatype(), RivetDatatype::Points);
        assert!(r.flags().is_empty());
        assert_eq!(r.max_distance(), f64::INFINITY);
    }

    #[test]
    fn the_points_fn_example() {
        let r = parse(POINTS_FN);
        assert_eq!(
            flags(&r),
            [
                ("datatype", Some("points_fn")),
                ("xlabel", Some("birth time")),
                ("xreverse", None)
            ]
        );
        assert_eq!(r.flag("xreverse").map(|f| f.line), Some(6));
        assert_eq!(
            r.data(),
            &RivetData::PointsFn {
                values: vec![3.0, 0.5, 4.0],
                coords: vec![0.0, 0.0, 1.1, 2.0, -2.0, 3.0],
                dim: 2
            }
        );
    }

    #[test]
    fn the_metric_examples_in_both_forms() {
        let full = parse(METRIC_FULL);
        let triangular = parse("--datatype metric\n# upper triangular\n2,3.2\n1.25\n");
        let expected = RivetData::Metric {
            distances: vec![0.0, 2.0, 3.2, 2.0, 0.0, 1.25, 3.2, 1.25, 0.0],
            n: 3,
        };
        assert_eq!(full.data(), &expected);
        assert_eq!(triangular.data(), &expected);
        let r = parse(METRIC_FN);
        assert_eq!(
            r.data(),
            &RivetData::MetricFn {
                values: vec![1.0, 1.1, -2.0],
                distances: vec![0.0, 2.0, 3.2, 2.0, 0.0, 1.25, 3.2, 1.25, 0.0],
                n: 3
            }
        );
        // One line alone: a 1 x 1 matrix, or two points when two values say so.
        assert_eq!(
            parse("--datatype metric\n0\n").data(),
            &RivetData::Metric {
                distances: vec![0.0],
                n: 1
            }
        );
        assert_eq!(
            parse("--datatype metric_fn\n5,7\n2\n").data(),
            &RivetData::MetricFn {
                values: vec![5.0, 7.0],
                distances: vec![0.0, 2.0, 2.0, 0.0],
                n: 2
            }
        );
    }

    #[test]
    fn the_bifiltration_example() {
        let r = parse(BIFILTRATION);
        assert!(firep_data(&r).is_none());
        let b = bifiltration_data(&r).expect("bifiltration data");
        assert_eq!(b.dims, [0, 0, 0, 0, 1, 1, 1, 2, 1, 1]);
        assert_eq!(b.offsets, [0, 0, 0, 0, 0, 2, 4, 6, 9, 11, 13]);
        assert_eq!(b.facets, [1, 0, 2, 0, 2, 1, 6, 5, 4, 3, 1, 3, 2]);
        assert_eq!(
            b.grade_offsets.as_deref(),
            Some(&[0, 1, 2, 3, 4, 5, 6, 7, 9, 10, 11][..])
        );
        let mut grades = vec![[0.0, 0.0]; 7];
        grades.extend([[0.0, 1.0], [1.0, 0.0], [1.0, 1.0], [1.0, 1.0]]);
        assert_eq!(b.grades, grades);
        // One grade a simplex: no grade offsets.
        let r = parse("--datatype bifiltration\n0 ; 1 2\n1 ; 1 2\n1 0 ; 1 2\n");
        let b = bifiltration_data(&r).expect("bifiltration data");
        assert_eq!(b.grade_offsets, None);
        assert_eq!(b.facets, [1, 0]);
        // --xreverse negates every x, a zero staying zero; -0 stays -0.
        let r = parse("--datatype bifiltration\n--xreverse\n0 ; -0 0 1 2\n");
        let b = bifiltration_data(&r).expect("bifiltration data");
        assert_eq!(b.grades, [[0.0, 0.0], [-1.0, 2.0]]);
        assert!(b.grades[0][0].is_sign_negative());
        let r = parse(&BIFILTRATION.replace("bifiltration\n", "bifiltration\n--yreverse\n"));
        let b = bifiltration_data(&r).expect("bifiltration data");
        assert_eq!(b.grades[8], [1.0, 0.0]);
        assert_eq!(b.grades[7], [0.0, -1.0]);
        assert!(b.grades.iter().all(|g| !g[0].is_sign_negative()));
    }

    #[test]
    fn the_firep_example() {
        let r = parse(FIREP);
        assert!(bifiltration_data(&r).is_none());
        let f = firep_data(&r).expect("FIRep data");
        assert_eq!(f.high.grades, [[1.0, 0.0], [0.0, 1.0]]);
        assert_eq!(f.high.offsets, [0, 3, 6]);
        assert_eq!(f.high.rows, [0, 1, 2, 0, 1, 2]);
        assert_eq!(f.low.grades, [[0.0, 0.0]; 3]);
        assert_eq!(f.low.offsets, [0, 2, 4, 6]);
        assert_eq!(f.low.rows, [1, 2, 0, 2, 0, 1]);
        assert_eq!(f.low_rank, 3);
        let r = parse("--datatype firep\n0 0 0\n");
        assert_eq!(
            r.data(),
            &RivetData::Firep(Firep {
                high: GradedMatrix {
                    offsets: vec![0],
                    ..GradedMatrix::default()
                },
                low: GradedMatrix {
                    offsets: vec![0],
                    ..GradedMatrix::default()
                },
                low_rank: 0
            })
        );
    }

    #[test]
    fn comments_blank_lines_commas_and_flags() {
        let r = parse(
            "--datatype points\r\n# comment\n\n  #indented comment\n0\u{a0}0\n1,\u{2003}0\n--maxdist  2.5 \n,,2 ,, 3,\n",
        );
        assert_eq!(
            r.data(),
            &RivetData::Points {
                coords: vec![0.0, 0.0, 1.0, 0.0, 2.0, 3.0],
                dim: 2
            }
        );
        assert_eq!(r.max_distance(), 2.5);
        // A repeated flag keeps its last line and its first place; a value
        // keeps its inner spaces.
        let r =
            parse("--xreverse\n--note two  words\n--datatype bifiltration\n--note last\n0 ; 0 0\n");
        assert_eq!(
            flags(&r),
            [
                ("xreverse", None),
                ("note", Some("last")),
                ("datatype", Some("bifiltration"))
            ]
        );
        assert_eq!(r.flag("note").map(|f| f.line), Some(4));
        assert_eq!(
            parse("--x \r y\n0\n")
                .flag("x")
                .and_then(|f| f.value.as_deref()),
            Some("y")
        );
        // Decimals as the documentation writes them.
        let r = parse("+1.5 .5 5. 1e2 -2E-1 007\n");
        assert_eq!(
            r.data(),
            &RivetData::Points {
                coords: vec![1.5, 0.5, 5.0, 100.0, -0.2, 7.0],
                dim: 6
            }
        );
        assert_eq!(parse("--maxdist 1e400\n0\n").max_distance(), f64::INFINITY);
    }

    #[test]
    fn values_of_the_wrong_kind_name_their_line() {
        for (text, message) in [
            ("0,0\nx,3\n", "line 2: coordinate must be a decimal number, got \"x\""),
            ("0 0\n0x1 0\n", "line 2: coordinate must be a decimal number, got \"0x1\""),
            ("0\u{1c}0\n", "line 1: coordinate must be a decimal number, got \"0\u{1c}0\""),
            ("\u{661} 0\n", "line 1: coordinate must be a decimal number, got \"\u{661}\""),
            ("Infinity\n", "line 1: coordinate must be a decimal number, got \"Infinity\""),
            ("--\n0 0\n", "line 1: a flag must have a name after \"--\", got \"--\""),
            ("-- x\n0 0\n", "line 1: a flag must have a name after \"--\", got \"-- x\""),
            ("--name ab\r c\n0 0\n", "line 1: a flag must have a name after \"--\", got \"--name ab\r c\""),
            ("--datatype\n0,0\n", "line 1: --datatype must be followed by one of \"points\", \"points_fn\", \"metric\", \"metric_fn\", \"bifiltration\" or \"firep\", got no value"),
            ("--maxdist soon\n0,0\n", "line 1: --maxdist must be a decimal number, got \"soon\""),
            ("--maxdist\n0,0\n", "line 1: --maxdist must be a decimal number, got no value"),
            ("--datatype bifiltration\n0 ; 0 0\n1 2 0 0\n", "line 3: a simplex line must be \"vertices ; bigrades\", got \"1 2 0 0\""),
            ("--datatype bifiltration\n0 ; 0 0 ; 1\n", "line 2: a simplex line must be \"vertices ; bigrades\", got \"0 ; 0 0 ; 1\""),
            ("--datatype bifiltration\na ; 0 0\n", "line 2: vertex must be a non-negative integer, got \"a\""),
            ("--datatype bifiltration\n0 ; 0 y\n", "line 2: bigrade must be a decimal number, got \"y\""),
            ("--datatype firep\n1 2 2\n0 0 ; 1 x\n0 0 ; 0\n0 0 ; 1\n", "line 3: row index must be a non-negative integer, got \"x\""),
            ("--datatype firep\n0 1 1\n0 0 0\n", "line 3: a generator line must be \"x y ; row indices\", got \"0 0 0\""),
            ("--homology x\n0 0\n", "line 1: --homology must be an integer from 0 to 254, got \"x\""),
            ("--homology 1 2\n0 0\n", "line 1: --homology must be an integer from 0 to 254, got \"1 2\""),
            ("\n--homology\n0 0\n", "line 2: --homology must be an integer from 0 to 254, got no value"),
            ("--xbins two\n0 0\n", "line 1: --xbins must be a non-negative integer, got \"two\""),
            ("--datatype bifiltration\n--ybins\n", "line 2: --ybins must be a non-negative integer, got no value"),
        ] {
            let (kind, got) = refusal(text);
            assert_eq!(got, message, "{text:?}");
            assert!(kind, "{text:?}");
        }
    }

    #[test]
    fn counts_and_ranges_name_their_line() {
        for (text, message) in [
            ("", "line 1: points must list at least one point, got none"),
            ("# only a comment\n", "line 1: points must list at least one point, got none"),
            ("--datatype points\n0,0\n1,2,5\n", "line 3: point must have 2 coordinates, got 3"),
            (",\n", "line 1: a data line must hold at least one coordinate, got none"),
            ("0 0\n1e999 0\n", "line 2: coordinate must be a finite decimal number, got \"1e999\""),
            ("--datatype cloud\n0,0\n", "line 1: --datatype must be one of \"points\", \"points_fn\", \"metric\", \"metric_fn\", \"bifiltration\" or \"firep\", got \"cloud\""),
            ("--datatype metric\n0,2,3.2\n2,0,1.25\n3.2,1.25\n", "line 4: matrix row must have 3 entries, got 2"),
            ("--datatype metric\n2,3.2\n1.25,4,9\n", "line 3: matrix row must have 1 entry, got 3"),
            ("--datatype metric\n1 2 3\n4 5\n6 7\n", "line 4: matrix row must have 1 entry, got 2"),
            ("--datatype metric\n", "line 1: metric must list a distance matrix, got none"),
            ("--datatype points_fn\n3,0.5,4\n0,0\n1.1,2\n", "line 2: values must have one value per point (2), got length 3"),
            ("--datatype points_fn\n", "line 1: points_fn must list the function values and the points, got none"),
            ("--datatype metric_fn\n1,2\n2,3.2\n1.25\n", "line 2: values must have one value per point (3), got length 2"),
            ("--datatype metric_fn\n1 2\n", "line 2: metric_fn must list a distance matrix after the function values, got none"),
            ("--datatype metric_fn\n", "line 1: metric_fn must list the function values and the distance matrix, got none"),
            ("--datatype bifiltration\n0 ; 0\n", "line 2: bigrades must be pairs \"x y\", got 1 number"),
            ("--datatype bifiltration\n0 ; \n", "line 2: bigrades must be pairs \"x y\", got 0 numbers"),
            ("--datatype bifiltration\n ; 0 0\n", "line 2: a simplex must have at least one vertex, got none"),
            ("--datatype bifiltration\n0 0 ; 0 0\n", "line 2: a simplex's vertices must be distinct, got 0 twice"),
            ("--datatype bifiltration\n0 ; 0 0\n0 ; 1 1\n", "line 3: a simplex must be listed once, got a second line for \"0\""),
            ("--datatype bifiltration\n0 ; 0 0\n0 1 ; 0 0\n", "line 3: the facet with vertices \"1\" must be listed as a simplex, got no such line"),
            ("--datatype bifiltration\n-1 ; 0 0\n", "line 2: vertex must be a non-negative integer, got \"-1\""),
            ("--datatype bifiltration\n0.5 ; 0 0\n", "line 2: vertex must be a non-negative integer, got \"0.5\""),
            ("--datatype firep\n", "line 1: firep must list the ranks \"t s r\", got none"),
            ("--datatype firep\n1 2\n", "line 2: the firep ranks must be 3 numbers \"t s r\", got 2"),
            ("--datatype firep\n0 1 1\n0 ; 0\n", "line 3: a generator's bigrade must be 2 numbers \"x y\", got 1"),
            ("--datatype firep\n1.5 0 0\n", "line 2: rank must be a non-negative integer, got \"1.5\""),
            ("--datatype firep\n2 1 1\n0 0 ; 0\n", "line 2: firep must have 4 data lines (the ranks, 2 of C2 and 1 of C1), got 2"),
            ("--datatype firep\n1 1 1\n0 0 ; 0\n0 0 ; 0\n0 0 ; 0\n0 0 ; 0\n", "line 5: firep must have 3 data lines (the ranks, 1 of C2 and 1 of C1), got an extra line"),
            ("--datatype firep\n1 1 2\n0 0 ; 0 2\n0 0 ; 1\n", "line 3: row index must be below 1 (the rank of C1), got 2"),
            ("--datatype firep\n0 1 1\n0 0 ; -1\n", "line 3: row index must be a non-negative integer, got \"-1\""),
            ("--datatype firep\n\n9007199254740991 9007199254740991 0\n", "line 3: firep must have 18014398509481984 data lines (the ranks, 9007199254740991 of C2 and 9007199254740991 of C1), got 1"),
            ("--homology -1\n0 0\n", "line 1: --homology must be an integer from 0 to 254, got \"-1\""),
            ("--homology 1.5\n0 0\n", "line 1: --homology must be an integer from 0 to 254, got \"1.5\""),
            ("--datatype firep\n--homology 255\n0 0 0\n", "line 2: --homology must be an integer from 0 to 254, got \"255\""),
            ("--xbins -1\n0 0\n", "line 1: --xbins must be a non-negative integer, got \"-1\""),
            ("--ybins 2.5\n0 0\n", "line 1: --ybins must be a non-negative integer, got \"2.5\""),
        ] {
            let (kind, got) = refusal(text);
            assert_eq!(got, message, "{text:?}");
            assert!(!kind, "{text:?}");
        }
        let many = (0..257)
            .map(|v| v.to_string())
            .collect::<Vec<_>>()
            .join(" ");
        assert_eq!(
            refusal(&format!("--datatype bifiltration\n{many} ; 0 0\n")).1,
            "line 2: a simplex must have at most 256 vertices, got 257"
        );
        let problem = parse_rivet_input("--datatype firep\n0 0 4294967296\n").unwrap_err();
        assert_eq!(
            problem,
            RivetError::Invalid(Error::TooLarge(
                "line 2: the rank of C0 is 4294967296; at most 4294967295 is supported".into()
            ))
        );
        assert_eq!(refusal_message(&problem), None);
        assert!(parse_rivet_input("--datatype firep\n0 0 4294967295\n").is_ok());
    }

    fn same(a: &Presentation, b: &Presentation) {
        assert_eq!(a.xs(), b.xs());
        assert_eq!(a.ys(), b.ys());
        assert_eq!(a.generator_grid(), b.generator_grid());
        assert_eq!(a.relation_grid(), b.relation_grid());
        assert_eq!(a.offsets(), b.offsets());
        assert_eq!(a.rows(), b.rows());
    }

    fn presentation(text: &str, degree: u32) -> Presentation {
        rivet_presentation(&parse(text), Some(degree)).expect("presentation of valid RIVET fixture")
    }

    fn refused(text: &str, degree: u32) -> String {
        let e = rivet_presentation(&parse(text), Some(degree))
            .expect_err("invalid RIVET presentation accepted");
        let (syntax, message) = refusal_message(&e).expect("unexpected capacity refusal");
        assert!(!syntax, "unexpected syntax error: {e}");
        message
    }

    const CLOUD: [f64; 14] = [
        0.0, 0.0, 1.0, 0.0, 1.0, 1.0, 0.0, 1.0, 0.5, 0.5, 2.0, 0.3, 1.7, 1.2,
    ];
    const VALUES: [f64; 7] = [0.0, 1.0, 0.0, 2.0, 1.0, 3.0, 2.0];

    fn cloud_text() -> String {
        CLOUD
            .chunks(2)
            .map(|p| format!("{} {}", p[0], p[1]))
            .collect::<Vec<_>>()
            .join("\n")
    }

    fn values_text(values: &[f64]) -> String {
        values
            .iter()
            .map(|v| v.to_string())
            .collect::<Vec<_>>()
            .join(" ")
    }

    /// The cloud's distance matrix, in the upper-triangular form.
    fn upper_text() -> String {
        let n = CLOUD.len() / 2;
        let d = |i: usize, j: usize| {
            crate::rips::graph::euclidean(&CLOUD[2 * i..2 * i + 2], &CLOUD[2 * j..2 * j + 2])
        };
        (0..n - 1)
            .map(|i| {
                (i + 1..n)
                    .map(|j| d(i, j).to_string())
                    .collect::<Vec<_>>()
                    .join(" ")
            })
            .collect::<Vec<_>>()
            .join("\n")
    }

    #[test]
    fn the_presentations_are_the_builders() {
        let cloud = cloud_text();
        let inf = f64::INFINITY;
        for degree in [0, 1] {
            // points: degree-Rips; points_fn: function-Rips, by decreasing
            // value with --xreverse, degree-Rips with --bifil degree.
            same(
                &presentation(&format!("{cloud}\n"), degree),
                &degree_rips_presentation_points(&CLOUD, 2, inf, degree).unwrap(),
            );
            same(
                &presentation(&format!("--maxdist 1.2\n{cloud}\n"), degree),
                &degree_rips_presentation_points(&CLOUD, 2, 1.2, degree).unwrap(),
            );
            let with_values = format!("--datatype points_fn\n{}\n{cloud}\n", values_text(&VALUES));
            same(
                &presentation(&with_values, degree),
                &function_rips_presentation_points(&CLOUD, 2, &VALUES, inf, degree).unwrap(),
            );
            same(
                &presentation(&with_values.replace("_fn\n", "_fn\n--xreverse\n"), degree),
                &function_rips_presentation_points(&CLOUD, 2, &negated(&VALUES), inf, degree)
                    .unwrap(),
            );
            same(
                &presentation(
                    &with_values.replace("_fn\n", "_fn\n--bifil degree\n"),
                    degree,
                ),
                &degree_rips_presentation_points(&CLOUD, 2, inf, degree).unwrap(),
            );
            // A built-in function, by decreasing value, whatever the file's
            // values, --xreverse and --bifil say; --bifil function alone is
            // balldensity[].
            let ecc =
                point_function_points(&CLOUD, 2, PointFunction::Eccentricity, Some(2.0)).unwrap();
            let by_ecc =
                function_rips_presentation_points(&CLOUD, 2, &negated(&ecc), inf, degree).unwrap();
            same(
                &presentation(&format!("--function eccentricity[ 2 ]\n{cloud}\n"), degree),
                &by_ecc,
            );
            same(
                &presentation(
                    &with_values.replace(
                        "_fn\n",
                        "_fn\n--xreverse\n--bifil degree\n--function eccentricity[2]\n",
                    ),
                    degree,
                ),
                &by_ecc,
            );
            let ball = point_function_points(&CLOUD, 2, PointFunction::BallDensity, None).unwrap();
            same(
                &presentation(&format!("--bifil function\n{cloud}\n"), degree),
                &function_rips_presentation_points(&CLOUD, 2, &negated(&ball), inf, degree)
                    .unwrap(),
            );
            // The metric space of the cloud: the same modules.
            let metric = format!("--datatype metric\n{}\n", upper_text());
            same(
                &presentation(&metric, degree),
                &degree_rips_presentation_points(&CLOUD, 2, inf, degree).unwrap(),
            );
            same(
                &presentation(
                    &metric.replace("metric\n", "metric\n--function eccentricity[2]\n"),
                    degree,
                ),
                &by_ecc,
            );
            let metric_fn = format!(
                "--datatype metric_fn\n{}\n{}\n",
                values_text(&VALUES),
                upper_text()
            );
            same(
                &presentation(&metric_fn, degree),
                &function_rips_presentation_points(&CLOUD, 2, &VALUES, inf, degree).unwrap(),
            );
        }
        // A bifiltration, multicritical or not, and a FIRep, whose degree
        // plays no part.
        let mut grades = vec![[0.0, 0.0]; 7];
        grades.extend([[0.0, 1.0], [1.0, 0.0], [1.0, 1.0], [1.0, 1.0]]);
        let multi = MulticriticalBifiltration::new(
            vec![0, 0, 0, 0, 1, 1, 1, 2, 1, 1],
            vec![0, 1, 2, 3, 4, 5, 6, 7, 9, 10, 11],
            grades,
            vec![0, 0, 0, 0, 0, 2, 4, 6, 9, 11, 13],
            vec![1, 0, 2, 0, 2, 1, 6, 5, 4, 3, 1, 3, 2],
        )
        .unwrap();
        for degree in [0, 1, 2] {
            same(
                &presentation(BIFILTRATION, degree),
                &multi.minimal_presentation(degree).unwrap(),
            );
        }
        let b = presentation(BIFILTRATION, 1);
        assert_eq!(b.generator_grades(), vec![[0.0, 0.0], [1.0, 1.0]]);
        assert_eq!(b.relation_grades(), vec![[1.0, 0.0], [0.0, 1.0]]);
        let f = presentation(FIREP, 0);
        assert_eq!(f.generator_grades(), vec![[0.0, 0.0]]);
        assert_eq!(f.relation_grades(), vec![[1.0, 0.0], [0.0, 1.0]]);
        same(&presentation(FIREP, 7), &f);
        let single = Bifiltration::new(
            vec![0, 0, 1],
            vec![[0.0, 0.0], [1.0, 0.0], [1.0, 2.0]],
            vec![0, 0, 0, 2],
            vec![1, 0],
        )
        .unwrap();
        same(
            &presentation("--datatype bifiltration\n0 ; 0 0\n1 ; 1 0\n0 1 ; 1 2\n", 0),
            &single.minimal_presentation(0).unwrap(),
        );
    }

    #[test]
    fn what_rivet_presentation_refuses() {
        let cloud = cloud_text();
        assert_eq!(
            refused(&format!("--function user\n{cloud}\n"), 0),
            "rivet_presentation: --function user needs function values in the file (--datatype points_fn)"
        );
        assert_eq!(
            refused(&format!("--datatype metric\n--function user\n{}\n", upper_text()), 0),
            "rivet_presentation: --function user needs function values in the file (--datatype metric_fn)"
        );
        let forms = "\"user\", \"balldensity[r]\", \"gaussian[σ]\" or \"eccentricity[p]\" (the brackets may be empty)";
        for (flag, got) in [
            ("--function balldensity", "\"balldensity\""),
            ("--function density[1]", "\"density[1]\""),
            ("--function constructor[]", "\"constructor[]\""),
            ("--function gaussian[x]", "\"gaussian[x]\""),
            ("--function Gaussian[1]", "\"Gaussian[1]\""),
            ("--function gaussian[1]]", "\"gaussian[1]]\""),
            ("--function gaussian [1]", "\"gaussian [1]\""),
            ("--function", "no value"),
        ] {
            assert_eq!(
                refused(&format!("{flag}\n{cloud}\n"), 0),
                format!("rivet_presentation: --function must be {forms}, got {got}")
            );
        }
        assert_eq!(
            refused(&format!("--yreverse\n{cloud}\n"), 0),
            "rivet_presentation: --yreverse would reverse the distances of a Rips bifiltration"
        );
        // The function's form is read before --yreverse.
        assert!(refused(&format!("--yreverse\n--function x\n{cloud}\n"), 0)
            .contains("--function must be"));
        assert_eq!(
            refused(&format!("--function balldensity[0]\n{cloud}\n"), 0),
            "balldensity radius must be a finite positive number, got 0"
        );
        assert_eq!(
            refused(&format!("\n--maxdist -1\n{cloud}\n"), 0),
            "line 2: --maxdist must be non-negative, got -1"
        );
        // A negative distance, the lower triangle first, on its line.
        assert_eq!(
            refused("--datatype metric\n0 1 2\n1 0 -3\n2 3 0\n", 0),
            "line 3: distance must be non-negative, got -3"
        );
        assert_eq!(
            refused("--datatype metric\n1 2\n-3\n", 0),
            "line 3: distance must be non-negative, got -3"
        );
        assert_eq!(
            refused("--datatype metric\n0 -1\n1 0\n", 0),
            "line 2: distance must be non-negative, got -1"
        );
        // Bifiltrations and FIReps take no --function and no --maxdist.
        let p = presentation(
            &format!("--function x\n--maxdist -1\n--yreverse\n{FIREP}"),
            1,
        );
        assert_eq!(p.num_generators(), 1);
        // What the builder refuses.
        assert!(
            refused("--datatype bifiltration\n0 ; 1 1\n1 ; 0 0\n0 1 ; 0 0\n", 1)
                .contains("bifiltration")
        );
        assert!(refused("--datatype firep\n1 1 1\n0 0 ; 0\n1 1 ; 0\n", 1).contains("high"));
    }

    /// ξ₀, ξ₁ and ξ₂ of the module of `text`, each sorted.
    fn xi(text: &str, degree: Option<u32>) -> [Vec<[f64; 2]>; 3] {
        let b = rivet_presentation(&parse(text), degree)
            .expect("presentation of valid RIVET fixture")
            .betti();
        [b.b0, b.b1, b.b2].map(|mut v| {
            v.sort_by(|p, q| p.partial_cmp(q).unwrap());
            v
        })
    }

    /// The Betti numbers of `text` are `want` (grades repeated by their
    /// multiplicity), to 1e-12.
    fn assert_xi(text: &str, degree: Option<u32>, want: [&[[f64; 2]]; 3]) {
        let got = xi(text, degree);
        for k in 0..3 {
            let mut w = want[k].to_vec();
            w.sort_by(|p, q| p.partial_cmp(q).unwrap());
            let near = |a: f64, b: f64| (a - b).abs() <= 1e-12 * b.abs().max(1.0);
            let observed = &got[k];
            assert!(
                observed.len() == w.len()
                    && observed
                        .iter()
                        .zip(&w)
                        .all(|(g, w)| near(g[0], w[0]) && near(g[1], w[1])),
                "{text:?}, xi_{k}: {observed:?}, expected {w:?}"
            );
        }
    }

    // The expected Betti numbers below are those RIVET 1.1.0 printed for
    // the same files (`rivet_console <file> --betti`, -H as the degree).

    const SQUARE_AND_TWO: &str =
        "--datatype points_fn\n0 0 0 0 3 5\n0 0\n1 0\n1 1\n0 1\n5 5\n9 9\n";

    #[test]
    fn the_homology_flag_is_the_default_degree() {
        let file = SQUARE_AND_TWO.replace("_fn\n", "_fn\n--homology 1\n");
        let h1: [&[[f64; 2]]; 3] = [&[[0.0, 1.0]], &[[0.0, 2f64.sqrt()]], &[]];
        assert_xi(&file, None, h1);
        assert_xi(SQUARE_AND_TWO, Some(1), h1);
        // A degree given overrides the file's, as -H does.
        let h0: [&[[f64; 2]]; 3] = [
            &[
                [0.0, 0.0],
                [0.0, 0.0],
                [0.0, 0.0],
                [0.0, 0.0],
                [3.0, 0.0],
                [5.0, 0.0],
            ],
            &[
                [0.0, 1.0],
                [0.0, 1.0],
                [0.0, 1.0],
                [3.0, 32f64.sqrt()],
                [5.0, 32f64.sqrt()],
            ],
            &[],
        ];
        assert_xi(&file, Some(0), h0);
        // Without --homology, degree 0.
        assert_xi(SQUARE_AND_TWO, None, h0);
        // Read as an integer from 0 to 254, on any kind of file.
        assert_eq!(parse(&file).homology(), Some(1));
        assert_eq!(parse(SQUARE_AND_TWO).homology(), None);
        assert_eq!(parse("--homology 254\n0\n").homology(), Some(254));
        assert_eq!(parse("--homology 1.0\n0\n").homology(), Some(1));
        let p = presentation(&format!("--homology 2\n{FIREP}"), 0);
        assert_eq!(p.num_generators(), 1);
    }

    #[test]
    fn bins_coarsen_as_rivet_does() {
        let line = "--datatype points_fn\n0 1 2 3 4\n0 0\n1 0\n3 0\n6 0\n10 0\n";
        let with = |flags: &str| line.replace("_fn\n", &format!("_fn\n{flags}\n"));
        let r = parse(&with("--xbins 3\n--ybins 4"));
        assert_eq!(r.bins(), [3, 4]);
        assert_eq!(parse(line).bins(), [0, 0]);
        // Grids from the least to the greatest grade, the least itself not
        // a grid value: x 4/3, 8/3, 4 over [0, 4], y 2.5, 5, 7.5, 10.
        assert_xi(
            &with("--xbins 3\n--ybins 4"),
            None,
            [
                &[[4.0 / 3.0, 2.5], [4.0, 2.5], [4.0, 2.5]],
                &[[4.0, 5.0], [4.0, 5.0]],
                &[],
            ],
        );
        // As many bins as distinct grades or more leaves the axis: 5 values
        // of x, 10 of y (0 and 9 distinct distances).
        assert_xi(
            &with("--xbins 5\n--ybins 9"),
            None,
            [
                &[
                    [0.0, 10.0 / 9.0],
                    [2.0, 10.0 / 9.0],
                    [3.0, 10.0 / 9.0],
                    [4.0, 10.0 / 9.0],
                ],
                &[[2.0, 20.0 / 9.0], [3.0, 30.0 / 9.0], [4.0, 40.0 / 9.0]],
                &[],
            ],
        );
        assert_xi(
            &with("--xbins 4\n--ybins 10"),
            None,
            [
                &[[1.0, 0.0], [1.0, 0.0], [2.0, 0.0], [3.0, 0.0], [4.0, 0.0]],
                &[[1.0, 1.0], [2.0, 2.0], [3.0, 3.0], [4.0, 4.0]],
                &[],
            ],
        );
        // Up to the longest edge kept, not --maxdist: 2.5, 5 under 5.5.
        assert_xi(
            &with("--maxdist 5.5\n--ybins 2"),
            None,
            [
                &[[0.0, 2.5], [3.0, 2.5], [4.0, 2.5]],
                &[[3.0, 5.0], [4.0, 5.0]],
                &[],
            ],
        );
        assert_xi(
            &with("--maxdist 5.5\n--ybins 5"),
            None,
            [
                &[[0.0, 1.0], [2.0, 1.0], [3.0, 1.0], [4.0, 1.0]],
                &[[2.0, 2.0], [3.0, 3.0], [4.0, 4.0]],
                &[],
            ],
        );
        assert_xi(
            &with("--maxdist 5.5\n--ybins 6"),
            None,
            [
                &[[0.0, 0.0], [1.0, 0.0], [2.0, 0.0], [3.0, 0.0], [4.0, 0.0]],
                &[[1.0, 1.0], [2.0, 2.0], [3.0, 3.0], [4.0, 4.0]],
                &[],
            ],
        );
        // The function values from 2: x 10/3, 14/3, 6.
        assert_xi(
            &with("--xbins 3\n--ybins 4").replace("0 1 2 3 4", "2 3 4 5 6"),
            None,
            [
                &[[10.0 / 3.0, 2.5], [6.0, 2.5], [6.0, 2.5]],
                &[[6.0, 5.0], [6.0, 5.0]],
                &[],
            ],
        );
        assert_xi(
            &with("--xbins 1\n--ybins 3").replace("0 1 2 3 4", "0 0 0 0 10"),
            None,
            [
                &[[10.0, 10.0 / 3.0], [10.0, 10.0 / 3.0]],
                &[[10.0, 20.0 / 3.0]],
                &[],
            ],
        );
        assert_xi(
            &with("--xbins 2\n--ybins 3").replace("0 1 2 3 4", "0 0 0 0 10"),
            None,
            [
                &[[0.0, 10.0 / 3.0], [10.0, 10.0 / 3.0]],
                &[[10.0, 20.0 / 3.0]],
                &[],
            ],
        );
        // A grid value with no grade on it: x 2.5, 5, 7.5, 10.
        assert_xi(
            &with("--xbins 4").replace("0 1 2 3 4", "0 0.1 0.2 0.3 10"),
            None,
            [
                &[[2.5, 0.0], [2.5, 0.0], [2.5, 0.0], [2.5, 0.0], [10.0, 0.0]],
                &[[2.5, 1.0], [2.5, 2.0], [2.5, 3.0], [10.0, 4.0]],
                &[],
            ],
        );
        // --xreverse: the grid over the negated values, -5 and 0.
        assert_xi(
            &with("--xreverse\n--xbins 2").replace("0 1 2 3 4", "0 0 0 1 10"),
            None,
            [
                &[[-5.0, 0.0], [0.0, 0.0], [0.0, 0.0], [0.0, 0.0], [0.0, 0.0]],
                &[[0.0, 1.0], [0.0, 2.0], [0.0, 3.0], [0.0, 4.0]],
                &[],
            ],
        );
        // A grade equal to a grid value in decimal is rounded to it: x 0.1,
        // 0.2, 0.3 over [0, 0.3]; y 0.2, 0.4, 0.6 over [0, 0.6].
        assert_xi(
            "--datatype points_fn\n--xbins 3\n0 0.1 0.2 0.3\n0 0\n1 0\n3 0\n6 0\n",
            None,
            [
                &[[0.1, 0.0], [0.1, 0.0], [0.2, 0.0], [0.3, 0.0]],
                &[[0.1, 1.0], [0.2, 2.0], [0.3, 3.0]],
                &[],
            ],
        );
        let metric = "--datatype metric_fn\n--ybins 3\n0 0 0 0\n0.1 0.3 0.6\n0.2 0.5\n0.3\n";
        assert_xi(
            metric,
            None,
            [&[[0.0, 0.2], [0.0, 0.2]], &[[0.0, 0.4]], &[]],
        );
        assert_xi(
            &metric.replace("--ybins 3", "--ybins 5"),
            None,
            [
                &[[0.0, 0.12], [0.0, 0.12], [0.0, 0.12]],
                &[[0.0, 0.24], [0.0, 0.36]],
                &[],
            ],
        );
    }

    #[test]
    fn bins_count_the_grades_of_the_whole_bifiltration() {
        // In degree 1 the module's generators and relations are all at
        // x = 0, but the bifiltration's x grades are 0, 3 and 5: two bins
        // over [0, 5] move them to 2.5.
        let degree_one = SQUARE_AND_TWO.replace("_fn\n", "_fn\n--homology 1\n");
        assert_xi(
            &degree_one.replace("--homology 1\n", "--homology 1\n--xbins 2\n"),
            None,
            [&[[2.5, 1.0]], &[[2.5, 2f64.sqrt()]], &[]],
        );
        // Two bins over [0, √162]: the loop is created and filled in at √162 / 2.
        assert_xi(
            &degree_one.replace("--homology 1\n", "--homology 1\n--ybins 2\n"),
            None,
            [&[], &[], &[]],
        );
        // Degree-Rips: the x grades are minus the degrees from the largest
        // to 0, every one of them, here -4 to 0.
        let points = "--datatype points\n0 0\n1 0\n3 0\n6 0\n10 0\n";
        let with = |flags: &str| format!("{flags}\n{points}");
        assert_xi(
            points,
            None,
            [
                &[
                    [-4.0, 6.0],
                    [-3.0, 3.0],
                    [-2.0, 2.0],
                    [-1.0, 1.0],
                    [0.0, 0.0],
                    [0.0, 0.0],
                    [0.0, 0.0],
                    [0.0, 0.0],
                    [0.0, 0.0],
                ],
                &[
                    [-3.0, 6.0],
                    [-2.0, 3.0],
                    [-1.0, 2.0],
                    [0.0, 1.0],
                    [0.0, 1.0],
                    [0.0, 2.0],
                    [0.0, 3.0],
                    [0.0, 4.0],
                ],
                &[],
            ],
        );
        assert_xi(
            &with("--xbins 2\n--ybins 3"),
            None,
            [
                &[[-2.0, 10.0 / 3.0], [0.0, 10.0 / 3.0]],
                &[[0.0, 20.0 / 3.0]],
                &[],
            ],
        );
        assert_xi(
            &with("--xbins 3"),
            None,
            [
                &[
                    [-8.0 / 3.0, 3.0],
                    [-4.0 / 3.0, 2.0],
                    [0.0, 0.0],
                    [0.0, 0.0],
                    [0.0, 0.0],
                    [0.0, 0.0],
                    [0.0, 0.0],
                ],
                &[
                    [-4.0 / 3.0, 3.0],
                    [0.0, 1.0],
                    [0.0, 2.0],
                    [0.0, 2.0],
                    [0.0, 3.0],
                    [0.0, 4.0],
                ],
                &[],
            ],
        );
        assert_xi(
            &with("--xbins 4"),
            None,
            [
                &[
                    [-3.0, 3.0],
                    [-2.0, 2.0],
                    [-1.0, 1.0],
                    [0.0, 0.0],
                    [0.0, 0.0],
                    [0.0, 0.0],
                    [0.0, 0.0],
                    [0.0, 0.0],
                ],
                &[
                    [-2.0, 3.0],
                    [-1.0, 2.0],
                    [0.0, 1.0],
                    [0.0, 1.0],
                    [0.0, 2.0],
                    [0.0, 3.0],
                    [0.0, 4.0],
                ],
                &[],
            ],
        );
        // Under --maxdist 4 the largest degree is 3: the grid -1.5, 0.
        assert_xi(
            &with("--maxdist 4\n--xbins 2"),
            None,
            [
                &[
                    [-1.5, 2.0],
                    [0.0, 0.0],
                    [0.0, 0.0],
                    [0.0, 0.0],
                    [0.0, 0.0],
                    [0.0, 0.0],
                ],
                &[[0.0, 1.0], [0.0, 2.0], [0.0, 2.0], [0.0, 3.0], [0.0, 4.0]],
                &[],
            ],
        );
        // An equilateral triangle: degrees 0 and 2 only, but -1 counts: three
        // grades, so two bins coarsen onto -1, 0.
        assert_xi(
            "--datatype metric\n--xbins 2\n1 1\n1\n",
            None,
            [
                &[[-1.0, 1.0], [0.0, 0.0], [0.0, 0.0], [0.0, 0.0]],
                &[[0.0, 1.0], [0.0, 1.0], [0.0, 1.0]],
                &[],
            ],
        );
        // A bifiltration: every grade of every cell, the triangle's in
        // degree 0 too; grids x 5, 8, 11 over [2, 11], y 19/3, 29/3, 13 over [3, 13].
        let bifiltration = "--datatype bifiltration\n--xbins 3\n--ybins 3\n0 ; 2 3\n1 ; 3 3\n2 ; 4 5\n3 ; 9 4\n0 1 ; 3 6\n1 2 ; 5 5\n0 2 ; 4 7\n0 1 2 ; 6 8\n2 3 ; 11 13\n";
        assert_xi(
            bifiltration,
            None,
            [
                &[[5.0, 19.0 / 3.0], [11.0, 19.0 / 3.0]],
                &[[11.0, 13.0]],
                &[],
            ],
        );
        assert_xi(
            bifiltration,
            Some(1),
            [&[[5.0, 29.0 / 3.0]], &[[8.0, 29.0 / 3.0]], &[]],
        );
        // Given reversed: the same grades after --xreverse.
        let reversed = bifiltration
            .lines()
            .map(|l| match l.split_once(" ; ") {
                Some((v, g)) => format!("{v} ; -{g}"),
                None => l.to_string(),
            })
            .collect::<Vec<_>>()
            .join("\n")
            .replace("--xbins", "--xreverse\n--xbins");
        assert_xi(
            &reversed,
            None,
            [
                &[[5.0, 19.0 / 3.0], [11.0, 19.0 / 3.0]],
                &[[11.0, 13.0]],
                &[],
            ],
        );
        // A tetrahedron at (20, 30) widens the range in degree 0.
        let tetrahedron = "--datatype bifiltration\n--xbins 2\n--ybins 2\n0 ; 0 0\n1 ; 0 0\n2 ; 0 0\n3 ; 1 1\n0 1 ; 0 0\n0 2 ; 0 0\n1 2 ; 0 0\n0 3 ; 2 2\n1 3 ; 2 2\n2 3 ; 2 2\n0 1 2 ; 3 3\n0 1 3 ; 4 4\n0 2 3 ; 4 4\n1 2 3 ; 4 4\n0 1 2 3 ; 20 30\n";
        assert_xi(tetrahedron, None, [&[[10.0, 15.0]], &[], &[]]);
        // Several grades a simplex: all of them count.
        let multi =
            "--datatype bifiltration\n--xbins 2\n--ybins 2\n0 ; 1 0 0 2\n1 ; 0 1\n0 1 ; 3 4 7 1\n";
        assert_xi(
            multi,
            None,
            [
                &[[3.5, 2.0], [3.5, 2.0]],
                &[[3.5, 4.0], [7.0, 2.0]],
                &[[7.0, 4.0]],
            ],
        );
        assert_xi(
            &multi.replace(" 2\n--ybins 2", " 3\n--ybins 3"),
            None,
            [
                &[[7.0 / 3.0, 4.0 / 3.0], [7.0 / 3.0, 4.0 / 3.0]],
                &[[14.0 / 3.0, 4.0], [7.0, 4.0 / 3.0]],
                &[[7.0, 4.0]],
            ],
        );
        // A FIRep: the grades of its generators, (20, 30) among them.
        let firep = "--datatype firep\n2 3 3\n2 1 ; 0 1 2\n20 30 ; 0 1 2\n0.5 0.25 ; 1 2\n0 0.5 ; 0 2\n2 0 ; 0 1\n";
        let with = |flags: &str| firep.replace("firep\n", &format!("firep\n{flags}\n"));
        assert_xi(firep, None, [&[[2.0, 0.5]], &[[2.0, 1.0]], &[]]);
        assert_xi(
            &with("--xbins 3"),
            None,
            [&[[20.0 / 3.0, 0.5]], &[[20.0 / 3.0, 1.0]], &[]],
        );
        assert_xi(&with("--ybins 4"), None, [&[], &[], &[]]);
        assert_xi(
            &with("--ybins 5"),
            None,
            [&[[2.0, 0.5]], &[[2.0, 1.0]], &[]],
        );
        assert_xi(&with("--xbins 2\n--ybins 2"), None, [&[], &[], &[]]);
    }

    #[test]
    fn an_empty_bifiltration_is_the_zero_module() {
        for text in [
            "--datatype bifiltration\n",
            "--datatype bifiltration\n--xlabel a\n# no simplices\n",
            "--datatype bifiltration\n--xbins 3\n--ybins 3\n",
            "--datatype firep\n0 0 0\n",
            "--datatype firep\n--xbins 2\n0 0 3\n",
        ] {
            for degree in [None, Some(0), Some(1)] {
                let p = rivet_presentation(&parse(text), degree).unwrap();
                assert_eq!((p.num_generators(), p.num_relations()), (0, 0), "{text:?}");
                assert!(p.xs().is_empty() && p.ys().is_empty());
            }
        }
        let r = parse("--datatype bifiltration\n");
        assert_eq!(
            r.data(),
            &RivetData::Bifiltration(RivetBifiltration {
                offsets: vec![0],
                ..RivetBifiltration::default()
            })
        );
    }

    #[test]
    fn rivet_contracts_malformed_numbers_keep_the_source_position() {
        for (header, body, line, label) in [
            ("points_fn", "1e+\n1 2", 2, "function value"),
            ("points_fn", "1\n1 1e+", 3, "coordinate"),
            ("metric_fn", "1e+\n0", 2, "function value"),
            ("metric_fn", "0\n1e+", 3, "distance"),
            ("metric", "1e+", 2, "distance"),
            ("firep", "0 1e+ 0", 2, "rank"),
            ("firep", "0 0 1e+", 2, "rank"),
            ("firep", "1 0 0\n1e+ 0 ;", 3, "bigrade"),
            ("firep", "1 0 0\n0 1e+ ;", 3, "bigrade"),
        ] {
            let text = format!("--datatype {header}\n{body}\n");
            let (wrong, message) = refusal(&text);
            assert!(wrong);
            assert_eq!(
                message,
                format!(
                    "line {line}: {label} must be a {}, got \"1e+\"",
                    if label == "rank" {
                        "non-negative integer"
                    } else {
                        "decimal number"
                    }
                )
            );
        }
        for (text, expected) in [
            ("1\n1 2", "line 2: matrix row must have 2 entries, got 1"),
            (
                "0 1 2 3\n1 2\n1 2\n1",
                "line 3: matrix row must have 3 entries, got 2",
            ),
            (
                "0 1 2\n1 2\n1 2",
                "line 4: matrix row must have 1 entry, got 2",
            ),
        ] {
            let e = parse_rivet_input(&format!("--datatype metric\n{text}\n")).unwrap_err();
            assert_eq!(Error::from(e), Error::InvalidInput(expected.into()));
        }
        assert_eq!(key(&[0, 2, 35]), "0 2 35");
        assert!(refused("--function gaussian[1\n0 0\n1 1\n", 0).contains("--function must be"));
    }

    #[test]
    fn errors_convert() {
        let e = parse_rivet_input("x\n").unwrap_err();
        assert_eq!(
            e.to_string(),
            "invalid input: line 1: coordinate must be a decimal number, got \"x\""
        );
        assert_eq!(
            Error::from(e),
            Error::InvalidInput("line 1: coordinate must be a decimal number, got \"x\"".into())
        );
        let e = parse_rivet_input("--datatype x\n").unwrap_err();
        assert!(e
            .to_string()
            .starts_with("invalid input: line 1: --datatype must be one of"));
    }
}
