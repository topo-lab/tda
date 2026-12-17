//! Persistence modules over the commutative ladder CL(n), computed from a
//! ladder filtration over GF(p).
//!
//! A [`LadderFiltration`] is one simplicial complex whose every simplex
//! carries the column at which it enters the lower row and the column at
//! which it enters the upper row of CL(n). From it this module computes, for
//! the homology module `H_q` over GF(p):
//!
//! - [`interval_approximation`]: the source-sink interval approximation ([26](https://topolab.ai/tda/docs/references/#hiraoka-nakashima-obayashi-and-xu-2023),
//!   Definitions 3.16 and 3.25), with `δ̃` (Definition 4.5); its
//!   [`Approximation::diagram`] is the connected persistence diagram
//!   (Definition 4.7). Any ladder length.
//! - [`decompose_cl4`]: for `n ≤ 4`, the exact decomposition into
//!   indecomposables. CL(4) has 76 of them, 55 intervals and the 21
//!   non-intervals N1 … N21 ([18](https://topolab.ai/tda/docs/references/#escolar-and-hiraoka-2016), [26](https://topolab.ai/tda/docs/references/#hiraoka-nakashima-obayashi-and-xu-2023)
//!   Figure 15); their multiplicities are solved from the ranks of 76
//!   alternating zigzag courses ([`course_rank`]). CL(1) to CL(3) are
//!   extended by zero into CL(4) and reported on CL(n).
//! - [`cl4_catalogue`] and [`cln_catalogue`]: the indecomposables and the
//!   courses those results are indexed by.
//! - [`rips_thinning_model`]: the ladder filtration of a point cloud and a
//!   subset of it, Vietoris–Rips complexes in both rows (the thinning model
//!   of [26](https://topolab.ai/tda/docs/references/#hiraoka-nakashima-obayashi-and-xu-2023) §5.2).
//!
//! Every rank comes from zigzag persistence of subcomplexes of the input
//! ([13](https://topolab.ai/tda/docs/references/#dey-and-hou-2022),
//! over GF(p)), as in [14](https://topolab.ai/tda/docs/references/#dey-kim-and-mémoli-2022); the representation of CL(n) is never
//! formed on that path. The read-back of the bars follows Dionysus 2's
//! `zigzag-cone.h` value convention. Interval ends are inclusive, as in
//! [26](https://topolab.ai/tda/docs/references/#hiraoka-nakashima-obayashi-and-xu-2023) (4.2).
//!
//! ```
//! use topolab_tda::ladder::{decompose_cl4, interval_approximation, Field, LadderFiltration};
//!
//! // A hollow triangle entering both rows at column 1 of CL(2).
//! let offsets = [0, 1, 2, 3, 5, 7, 9];
//! let vertices = [0, 1, 2, 0, 1, 1, 2, 0, 2];
//! let f = LadderFiltration::new(2, &offsets, &vertices, &[1; 6], &[1; 6])?;
//! let field = Field::new(3)?;
//! let d = decompose_cl4(&f, 1, field)?;
//! assert_eq!(d.multiplicities.iter().sum::<u64>(), 1);
//! let a = interval_approximation(&f, 1, field)?;
//! assert_eq!(a.diagram().line_segments.len(), 1);
//! # Ok::<(), topolab_tda::ladder::LadderError>(())
//! ```

mod approx;
#[cfg(test)]
mod brick_search;
mod cl4;
// Generated files: kept byte-for-byte as their generators write them.
#[rustfmt::skip]
#[cfg_attr(not(test), allow(dead_code))]
mod cl4_data;
#[rustfmt::skip]
mod cl4_bricks;
mod complex;
mod courses;
mod error;
mod exact;
mod field;
#[cfg(test)]
mod homology;
mod linalg;
mod models;
mod quiver;
mod repr;
#[cfg(test)]
mod rng;
mod zigzag;

pub use approx::{Approximation, ConnectedDiagram, LineSegment, RowPoint};
pub use cl4::{ClnIndecomposable, Decomposition};
pub use complex::LadderFiltration;
pub use error::LadderError;
pub use field::Field;
pub use quiver::{intervals, Interval, Vertex};

/// The number of indecomposables of CL(4): 55 intervals, then N1 … N21.
pub const CL4_COUNT: usize = cl4::COUNT;
/// The number of interval indecomposables of CL(4), the first of
/// [`CL4_COUNT`].
pub const CL4_INTERVALS: usize = cl4::INTERVALS;

// At most 64 vertices per simplex. In all degrees above 63 the
// chain group is zero. Use its first zero degree so q + 1 and q + 2
// stay representable throughout truncation and cone reduction.
fn ladder_degree(q: u8) -> u8 {
    q.min(64)
}

/// The source-sink interval approximation of `H_q` of `f` over `field`:
/// `c^ξss`, `δ` and `δ̃` per interval of CL(n), in the order of
/// [`intervals`]`(f.n())`.
pub fn interval_approximation(
    f: &LadderFiltration,
    q: u8,
    field: Field,
) -> Result<Approximation, LadderError> {
    approx::approximate(f, ladder_degree(q), field)
}

/// The exact decomposition of `H_q` of `f` over `field` on CL(n), `n ≤ 4`:
/// the 76 course ranks and the 76 multiplicities, indexed as in
/// [`cl4_catalogue`] (on the extension by zero when `n < 4`).
pub fn decompose_cl4(
    f: &LadderFiltration,
    q: u8,
    field: Field,
) -> Result<Decomposition, LadderError> {
    cl4::decompose(f, ladder_degree(q), field)
}

/// The course function ([26](https://topolab.ai/tda/docs/references/#hiraoka-nakashima-obayashi-and-xu-2023) (4.1)) of `H_q` of `f` along
/// `labels`, an alternating zigzag course of CL(n) (Definition 4.2), by one
/// zigzag persistence computation.
pub fn course_rank(
    f: &LadderFiltration,
    labels: &[Vertex],
    q: u8,
    field: Field,
) -> Result<u64, LadderError> {
    courses::course_rank(f, labels, ladder_degree(q), field)
}

/// One indecomposable of CL(4).
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct Cl4Indecomposable {
    /// `[b,d]_1`, `[b,d]_2`, `[b2,d2]_2 ⊔ [b1,d1]_1`, or `N1` … `N21`.
    pub name: String,
    /// The interval, `None` for N1 … N21.
    pub interval: Option<Interval>,
    /// The dimensions at the 8 vertices, index `(row − 1)·4 + column − 1`.
    pub dimension_vector: [usize; 8],
}

/// One of the 76 alternating zigzag courses whose ranks determine a CL(4)
/// decomposition.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct Cl4Course {
    /// The course's name in the course list.
    pub id: &'static str,
    /// What the course list says about it.
    pub remark: &'static str,
    /// Its vertices, alternating forward and backward from the first arrow.
    pub labels: Vec<Vertex>,
}

/// The indecomposables of CL(4) and the courses of [`decompose_cl4`].
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct Cl4Catalogue {
    /// The 76 indecomposables, in the order of [`Decomposition::multiplicities`].
    pub indecomposables: Vec<Cl4Indecomposable>,
    /// The 76 courses, in the order of [`Decomposition::course_ranks`].
    pub courses: Vec<Cl4Course>,
}

/// The 76 indecomposables of CL(4) and the 76 courses.
pub fn cl4_catalogue() -> Cl4Catalogue {
    let all = intervals(cl4::N);
    let indecomposables = cl4::names()
        .into_iter()
        .enumerate()
        .map(|(k, name)| Cl4Indecomposable {
            name,
            interval: all.get(k).copied(),
            dimension_vector: cl4::dimension_vector(k),
        })
        .collect();
    let courses = cl4::courses()
        .into_iter()
        .zip(cl4::course_meta())
        .map(|(labels, (id, remark))| Cl4Course { id, remark, labels })
        .collect();
    Cl4Catalogue {
        indecomposables,
        courses,
    }
}

/// The indecomposables of CL(n), `1 ≤ n ≤ 4`, through their extension by
/// zero into CL(4): 3, 11, 29 and 76 of them.
pub fn cln_catalogue(n: u32) -> Result<Vec<ClnIndecomposable>, LadderError> {
    if n == 0 || n > cl4::N {
        return Err(LadderError::InvalidInput(format!(
            "CL({n}) does not embed in CL(4)"
        )));
    }
    Ok(cl4::cln_catalogue(n))
}

/// The Rips thinning model of [26](https://topolab.ai/tda/docs/references/#hiraoka-nakashima-obayashi-and-xu-2023) §5.2, with Vietoris–Rips
/// complexes: `points` is `count × dim` row-major, `in_lower[i]` says whether
/// point `i` is in the lower row's subset, `thresholds` are the strictly
/// increasing edge lengths of columns 1 to n (a simplex enters at the first
/// one not below its diameter), and simplices up to `max_simplex_dim` (at
/// most 8) are built.
pub fn rips_thinning_model(
    points: &[f64],
    dim: usize,
    in_lower: &[bool],
    thresholds: &[f64],
    max_simplex_dim: usize,
) -> Result<LadderFiltration, LadderError> {
    if max_simplex_dim > 8 {
        return Err(LadderError::InvalidInput(
            "maxSimplexDim above 8 is not supported".into(),
        ));
    }
    models::rips_ladder(points, dim, in_lower, thresholds, max_simplex_dim)
}

#[cfg(test)]
mod ladder_contracts {
    use super::*;
    use linalg::Mat;
    use quiver::{cover, hull, IntervalIndex};
    use repr::Module;

    #[test]
    fn empty_and_malformed_complexes() {
        let empty = LadderFiltration::new(1, &[0], &[], &[], &[]).unwrap();
        assert!(empty.is_empty());
        for (n, offsets, vertices, why) in [
            (0, vec![0], vec![], "at least 1"),
            (1, vec![], vec![], "offsets must have length"),
            (1, vec![1, 1], vec![0], "offsets must start"),
            (1, vec![0, 0], vec![], "simplex 0 has no vertices"),
            (1, vec![0, 65], (0..65).collect(), "dimensions above 63"),
        ] {
            let err = LadderFiltration::new(n, &offsets, &vertices, &[1], &[1]).unwrap_err();
            assert!(err.to_string().contains(why));
        }
    }
    #[test]
    fn malformed_arrows_and_a_zero_map() {
        let no_maps = || [vec![], vec![]];
        assert_eq!(
            Module::new(1, vec![], no_maps(), vec![]).unwrap_err(),
            "expected 2 dimensions"
        );
        assert_eq!(
            Module::new(1, vec![1, 2], no_maps(), vec![]).unwrap_err(),
            "wrong number of arrow matrices"
        );
        assert_eq!(
            Module::new(1, vec![1, 2], no_maps(), vec![Mat::zeros(1, 2)]).unwrap_err(),
            "arrow (1,1)→(1,2) is 1×2, expected 2×1"
        );
        for p in [2, 7] {
            let f = Field::new(p).unwrap();
            for forward in [false, true] {
                assert_eq!(
                    repr::zigzag_rank(f, &[2, 2], &[(forward, Mat::identity(2))]),
                    2
                );
                assert_eq!(
                    repr::zigzag_rank(f, &[2, 2], &[(forward, Mat::zeros(2, 2))]),
                    0
                );
            }
        }
    }
    const EMPTY: Interval = Interval {
        upper: None,
        lower: None,
    };
    #[test]
    fn disconnected_hulls_and_corner_completion() {
        assert!(!Interval::lower_row(0, 1).is_valid(2));
        assert!(!EMPTY.is_valid(3));
        assert_eq!(EMPTY.to_string(), "∅");
        assert_eq!(cover(3, &EMPTY), []);
        assert_eq!(hull(3, &[]), None);
        assert_eq!(hull(3, &[Vertex::new(1, 2), Vertex::new(3, 1)]), None);
        assert_eq!(
            hull(3, &[Vertex::new(1, 1), Vertex::new(3, 1)]),
            Some(Interval::lower_row(1, 3))
        );
        let iv = Interval::two_row(1, 4, 1, 4);
        let mut corners = iv.corner_complete();
        corners.sort();
        let mut expected = vec![
            Vertex::new(1, 1),
            Vertex::new(4, 1),
            Vertex::new(1, 2),
            Vertex::new(4, 2),
        ];
        expected.sort();
        assert_eq!(corners, expected);
    }
    #[test]
    #[should_panic(expected = "the empty set is not an interval")]
    fn empty_interval_has_no_index() {
        IntervalIndex::new(2).index(&EMPTY);
    }
    #[test]
    #[should_panic(expected = "unexpected shape")]
    fn empty_interval_has_no_course() {
        EMPTY.ss_course();
    }
    #[test]
    #[should_panic(expected = "a zigzag of 2 spaces has 1 arrows")]
    fn missing_arrow() {
        repr::zigzag_rank(Field::new(2).unwrap(), &[1, 1], &[]);
    }
}

#[test]
fn dimension_contracts_above_the_largest_ladder_simplex() {
    let lf = LadderFiltration::new(1, &[0, 1], &[0], &[1], &[1]).unwrap();
    for p in [2, 3] {
        let field = Field::new(p).unwrap();
        for q in [64, 254, 255] {
            assert_eq!(course_rank(&lf, &[Vertex::new(1, 1)], q, field).unwrap(), 0);
            let a = interval_approximation(&lf, q, field).unwrap();
            assert_eq!(a.compressed, vec![0; intervals(1).len()]);
            assert_eq!(a.delta, vec![0; intervals(1).len()]);
            let d = decompose_cl4(&lf, q, field).unwrap();
            assert_eq!(d.multiplicities, vec![0; CL4_COUNT]);
        }
    }
}
