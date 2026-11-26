//! Typed-array adapters over `tda-ladder`, testable natively. The wasm
//! surface in `lib.rs` only converts errors.
//!
//! A ladder filtration crosses the boundary as four flat arrays:
//! `offsets` (`count + 1` entries, starting at 0), `vertices` (the vertex
//! lists of the simplices, concatenated), and `lower`, `upper` (the entry
//! column of each simplex in the lower and upper row, `1..=n`, `0` = never).

use tda_ladder::approx::approximate;
use tda_ladder::cl4;
use tda_ladder::complex::LadderFiltration;
use tda_ladder::courses::course_rank;
use tda_ladder::ladder::intervals;
use tda_ladder::models::rips_ladder;
use tda_ladder::{Field, LadderError, Vertex};

fn dim_arg(q: u32) -> Result<u8, LadderError> {
    u8::try_from(q)
        .ok()
        .filter(|&d| d < 62)
        .ok_or_else(|| LadderError::InvalidInput(format!("homology dimension {q} is out of range")))
}

fn count(x: u64, what: &str) -> Result<u32, LadderError> {
    u32::try_from(x)
        .map_err(|_| LadderError::Inconsistent(format!("{what} {x} does not fit in 32 bits")))
}

fn signed(x: i64, what: &str) -> Result<i32, LadderError> {
    i32::try_from(x)
        .map_err(|_| LadderError::Inconsistent(format!("{what} {x} does not fit in 32 bits")))
}

pub fn filtration(
    n: u32,
    offsets: &[u32],
    vertices: &[u32],
    lower: &[u32],
    upper: &[u32],
) -> Result<LadderFiltration, LadderError> {
    LadderFiltration::new(n, offsets, vertices, lower, upper)
}

/// The source-sink interval approximation, flattened.
pub struct Approx {
    /// 4 per interval: `b2, d2, b1, d1` (inclusive ends; 0, 0 for an absent row).
    pub intervals: Vec<u32>,
    pub compressed: Vec<u32>,
    pub delta: Vec<i32>,
    pub delta_tilde: Vec<i32>,
}

pub fn interval_approximation(
    n: u32,
    offsets: &[u32],
    vertices: &[u32],
    lower: &[u32],
    upper: &[u32],
    q: u32,
    p: u32,
) -> Result<Approx, LadderError> {
    let lf = filtration(n, offsets, vertices, lower, upper)?;
    let a = approximate(&lf, dim_arg(q)?, Field::new(p)?)?;
    let mut iv = Vec::with_capacity(4 * a.delta.len());
    for i in intervals(n) {
        let (b2, d2) = i.upper.unwrap_or((0, 0));
        let (b1, d1) = i.lower.unwrap_or((0, 0));
        iv.extend_from_slice(&[b2, d2, b1, d1]);
    }
    Ok(Approx {
        intervals: iv,
        compressed: a
            .compressed
            .iter()
            .map(|&x| count(x, "compressed multiplicity"))
            .collect::<Result<_, _>>()?,
        delta: a
            .delta
            .iter()
            .map(|&x| signed(x, "multiplicity"))
            .collect::<Result<_, _>>()?,
        delta_tilde: a
            .delta_tilde
            .iter()
            .map(|&x| signed(x, "multiplicity"))
            .collect::<Result<_, _>>()?,
    })
}

/// The exact decomposition of `H_q` on CL(n), `n ≤ 4` (CL(1)…CL(3) by
/// extension by zero into CL(4)): 76 course ranks and 76 multiplicities, both
/// indexed as on CL(4).
pub fn cl4_decompose(
    n: u32,
    offsets: &[u32],
    vertices: &[u32],
    lower: &[u32],
    upper: &[u32],
    q: u32,
    p: u32,
) -> Result<(Vec<u32>, Vec<u32>), LadderError> {
    if n == 0 || n > cl4::N {
        return Err(LadderError::InvalidInput(format!(
            "the exact decomposition is for CL(n) with n ≤ 4 (CL(1)…CL(3) embed in CL(4)); got n = {n}"
        )));
    }
    let lf = filtration(n, offsets, vertices, lower, upper)?;
    let d = cl4::decompose(&lf, dim_arg(q)?, Field::new(p)?)?;
    let ranks = d
        .course_ranks
        .iter()
        .map(|&x| count(x, "course rank"))
        .collect::<Result<_, _>>()?;
    let mult = d
        .multiplicities
        .iter()
        .map(|&x| count(x, "multiplicity"))
        .collect::<Result<_, _>>()?;
    Ok((ranks, mult))
}

/// The indecomposables of CL(n), `n ≤ 4`, through their extension by zero:
/// for each, its CL(4) index, its CL(n) name (newline-separated) and its CL(n)
/// dimension vector (`2n` entries, index `(row−1)·n + col−1`).
pub struct ClnCatalogue {
    pub cl4_indices: Vec<u32>,
    pub names: String,
    pub dimension_vectors: Vec<u32>,
}

pub fn cln_catalogue(n: u32) -> Result<ClnCatalogue, LadderError> {
    if n == 0 || n > cl4::N {
        return Err(LadderError::InvalidInput(format!(
            "CL({n}) does not embed in CL(4)"
        )));
    }
    let cat = cl4::cln_catalogue(n);
    Ok(ClnCatalogue {
        cl4_indices: cat.iter().map(|x| x.cl4_index as u32).collect(),
        names: cat
            .iter()
            .map(|x| x.name.as_str())
            .collect::<Vec<_>>()
            .join("\n"),
        dimension_vectors: cat
            .iter()
            .flat_map(|x| x.dims.iter().map(|&d| d as u32))
            .collect(),
    })
}

/// The course function (4.1) along `labels` (`column, row` pairs).
#[allow(clippy::too_many_arguments)]
pub fn course_function(
    n: u32,
    offsets: &[u32],
    vertices: &[u32],
    lower: &[u32],
    upper: &[u32],
    labels: &[u32],
    q: u32,
    p: u32,
) -> Result<u32, LadderError> {
    if labels.len() % 2 != 0 {
        return Err(LadderError::InvalidInput(
            "course labels are (column, row) pairs".into(),
        ));
    }
    let lf = filtration(n, offsets, vertices, lower, upper)?;
    let mut vs = Vec::with_capacity(labels.len() / 2);
    for pair in labels.chunks(2) {
        let row = u8::try_from(pair[1])
            .ok()
            .filter(|&r| r == 1 || r == 2)
            .ok_or_else(|| {
                LadderError::InvalidInput(format!("row {} is neither 1 nor 2", pair[1]))
            })?;
        vs.push(Vertex::new(pair[0], row));
    }
    count(
        course_rank(&lf, &vs, dim_arg(q)?, Field::new(p)?)?,
        "course rank",
    )
}

/// The CL(4) catalogue: names (newline-separated), dimension vectors (8 per
/// indecomposable, index `(row−1)·4 + col−1`), course labels (flattened
/// `col,row` pairs) with their offsets, course ids and remarks
/// (newline-separated).
pub struct Catalogue {
    pub names: String,
    pub dimension_vectors: Vec<u32>,
    pub course_offsets: Vec<u32>,
    pub course_labels: Vec<u32>,
    pub course_ids: String,
    pub course_remarks: String,
}

pub fn cl4_catalogue() -> Catalogue {
    let mut dimension_vectors = Vec::with_capacity(cl4::COUNT * 8);
    for k in 0..cl4::COUNT {
        dimension_vectors.extend(cl4::dimension_vector(k).iter().map(|&x| x as u32));
    }
    let mut course_offsets = vec![0u32];
    let mut course_labels = Vec::new();
    for c in cl4::courses() {
        for v in c {
            course_labels.extend_from_slice(&[v.col, v.row as u32]);
        }
        course_offsets.push((course_labels.len() / 2) as u32);
    }
    let meta = cl4::course_meta();
    Catalogue {
        names: cl4::names().join("\n"),
        dimension_vectors,
        course_offsets,
        course_labels,
        course_ids: meta.iter().map(|m| m.0).collect::<Vec<_>>().join("\n"),
        course_remarks: meta.iter().map(|m| m.1).collect::<Vec<_>>().join("\n"),
    }
}

/// The Rips thinning ladder, flattened like the input of the other
/// functions.
pub struct Filtration {
    pub n: u32,
    pub offsets: Vec<u32>,
    pub vertices: Vec<u32>,
    pub lower: Vec<u32>,
    pub upper: Vec<u32>,
}

pub fn rips_thinning_ladder(
    points: &[f64],
    dim: u32,
    in_lower: &[u8],
    thresholds: &[f64],
    max_dim: u32,
) -> Result<Filtration, LadderError> {
    if max_dim > 8 {
        return Err(LadderError::InvalidInput(
            "maxSimplexDim above 8 is not supported".into(),
        ));
    }
    let keep: Vec<bool> = in_lower.iter().map(|&x| x != 0).collect();
    let lf = rips_ladder(points, dim as usize, &keep, thresholds, max_dim as usize)?;
    let mut offsets = vec![0u32];
    let mut vertices = Vec::new();
    let mut lower = Vec::with_capacity(lf.len());
    let mut upper = Vec::with_capacity(lf.len());
    for s in 0..lf.len() {
        vertices.extend_from_slice(lf.vertices(s));
        offsets.push(vertices.len() as u32);
        lower.push(lf.entry(s, 1));
        upper.push(lf.entry(s, 2));
    }
    Ok(Filtration {
        n: lf.n(),
        offsets,
        vertices,
        lower,
        upper,
    })
}

#[cfg(test)]
mod tests {
    use super::*;

    /// The module's panic hook (memory-phase's, installed by every export)
    /// reports a buffer too large to lay out, and no other panic, as
    /// TOO_LARGE.
    #[test]
    fn a_capacity_overflow_panic_is_told_apart() {
        let caught = |f: fn() -> usize| std::panic::catch_unwind(f).unwrap_err();
        let grown = caught(|| {
            let mut v = vec![0u64; 4];
            v.reserve(usize::MAX - 2);
            v.len()
        });
        assert!(memory_phase::capacity_overflow(grown.as_ref()));
        let index = caught(|| {
            let v: Vec<u32> = Vec::new();
            v[std::hint::black_box(1)] as usize
        });
        assert!(!memory_phase::capacity_overflow(index.as_ref()));
    }

    /// Example 4.10's filtration X_a through the flat interface.
    #[test]
    fn flat_round_trip() {
        let s: Vec<Vec<u32>> = vec![
            vec![0],
            vec![1],
            vec![2],
            vec![3],
            vec![4],
            vec![3, 4],
            vec![2, 4],
            vec![0, 4],
            vec![2, 3],
            vec![0, 2],
            vec![1, 2],
            vec![0, 1],
            vec![0, 3],
            vec![2, 3, 4],
            vec![0, 2, 4],
            vec![0, 3, 4],
            vec![0, 1, 2],
        ];
        let upper = vec![1, 1, 1, 1, 1, 2, 2, 2, 3, 3, 3, 3, 3, 3, 3, 3, 4];
        let lower = vec![1, 1, 1, 0, 0, 0, 0, 0, 0, 3, 3, 3, 0, 0, 0, 0, 4];
        let mut offsets = vec![0u32];
        let mut verts = Vec::new();
        for x in &s {
            verts.extend_from_slice(x);
            offsets.push(verts.len() as u32);
        }
        let a = interval_approximation(4, &offsets, &verts, &lower, &upper, 1, 2).unwrap();
        assert_eq!(a.intervals.len(), 4 * 55);
        let k = (0..55)
            .find(|&k| a.intervals[4 * k..4 * k + 4] == [3, 3, 3, 3])
            .unwrap();
        assert_eq!(a.delta[k], 1);
        let (ranks, mult) = cl4_decompose(4, &offsets, &verts, &lower, &upper, 1, 2).unwrap();
        assert_eq!(ranks.len(), 76);
        assert_eq!(mult[k], 1);
        assert_eq!(mult.iter().sum::<u32>(), 1);
        let c = course_function(4, &offsets, &verts, &lower, &upper, &[3, 1, 3, 2], 1, 2).unwrap();
        assert_eq!(c, 1);
        assert!(interval_approximation(4, &offsets, &verts, &lower, &upper, 1, 4).is_err());
        assert!(course_function(4, &offsets, &verts, &lower, &upper, &[3, 2, 3, 1], 1, 2).is_err());
        let cat = cl4_catalogue();
        assert_eq!(cat.names.lines().count(), 76);
        // CL(1): a hollow triangle in both rows is H_1 = [1,1]_2 ⊔ [1,1]_1.
        let (_, m1) = cl4_decompose(
            1,
            &[0, 1, 2, 3, 5, 7, 9],
            &[0, 1, 2, 0, 1, 1, 2, 0, 2],
            &[1; 6],
            &[1; 6],
            1,
            3,
        )
        .unwrap();
        let c1 = cln_catalogue(1).unwrap();
        assert_eq!(
            c1.names.lines().collect::<Vec<_>>(),
            ["[1,1]_1", "[1,1]_2", "[1,1]_2 ⊔ [1,1]_1"]
        );
        assert_eq!(m1.iter().sum::<u32>(), 1);
        assert_eq!(m1[c1.cl4_indices[2] as usize], 1);
        assert!(cl4_decompose(5, &offsets, &verts, &lower, &upper, 1, 2).is_err());
        assert_eq!(cat.course_offsets.len(), 77);
    }
}
