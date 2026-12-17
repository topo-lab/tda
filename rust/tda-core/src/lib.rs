//! # Dimensions and coefficients
//! Both `max_simplex_dim` and `max_simplex_dimension` specify the same limit.
//! Maximum simplex dimension k. Construct at most the k-skeleton.
//! `coeff`, `coeff_field` and `modulus` all specify the same parameter.
//! Prime modulus p for the coefficient field 𝔽ₚ. Representative coefficients are field elements.
//!
//! Persistent homology engines for topolab TDA.
//!
//! * [`rips`]: Vietoris–Rips persistence of a point cloud or a distance
//!   matrix. H0 by union-find; higher dimensions by persistent cohomology with
//!   clearing, implicit coboundaries and apparent/emergent pairs ([3](https://topolab.ai/tda/docs/references/#bauer-2021)), over a filtration refined by
//!   edge rank; optional edge collapse ([5](https://topolab.ai/tda/docs/references/#boissonnat-and-pritam-2020), [23](https://topolab.ai/tda/docs/references/#glisse-and-pritam-2022)) before the higher dimensions. Representatives of
//!   the pairs: cocycles (the cohomology reduction's columns) or cycles (a
//!   homology reduction over the death simplices, [12](https://topolab.ai/tda/docs/references/#de-silva-morozov-and-vejdemo-johansson-2011)).
//! * [`cubical`]: sublevel-set persistence of 2D images (T- and
//!   V-construction) and 3D volumes (T-construction) by union-find, with
//!   Alexander duality for the top dimension, and a cohomology reduction for
//!   H1 of volumes.
//! * [`complex`]: filtered complexes as flat arrays, without a simplex
//!   tree: flag (Vietoris–Rips) complexes by clique enumeration, explicit
//!   complexes validated and ordered, and the cells of cubical complexes,
//!   all in one documented order, with facets for persistence.
//! * [`persistence`]: the persistence of any filtered cell complex over
//!   Z/p, by homology with the twist or cohomology with clearing ([8](https://topolab.ai/tda/docs/references/#chen-and-kerber-2011), [3](https://topolab.ai/tda/docs/references/#bauer-2021)), dimension 0 by the elder rule.
//! * [`alpha`]: the weighted alpha complex (3D) and the Delaunay–Čech
//!   complex (dimension 1 to 3) from points to persistence, on the regular
//!   triangulations.
//! * [`geometry`]: the point-cloud geometry of the Čech and witness
//!   complexes: smallest enclosing balls in any dimension, the power sphere,
//!   the nerve of a pairwise graph, the full Čech complex, a kd-tree,
//!   farthest-point sampling and the relaxed weak witness complex.
//! * [`triangulation`]: regular (weighted Delaunay) triangulations with
//!   exact predicates and a consistent symbolic perturbation, under the
//!   weighted alpha, Delaunay–Čech and order-k Delaunay mosaic builders.
//! * [`kfold`]: the order-k Delaunay mosaic complex in 3D, the order-k
//!   Delaunay mosaic filtered by the squared radius function ([16](https://topolab.ai/tda/docs/references/#edelsbrunner-and-osang-2018)), on the [`triangulation`].
//! * [`zigzag`]: zigzag persistence over Z/2 by the FastZigzag conversion
//!   ([13](https://topolab.ai/tda/docs/references/#dey-and-hou-2022)) to one ordinary filtration of a cone, reduced
//!   by [`persistence`].
//! * [`two_parameter`]: two-parameter persistent homology over Z/2: minimal
//!   presentations by the bigraded reduction [33](https://topolab.ai/tda/docs/references/#lesnick-and-wright-2022)
//!   with the lazy queue [29](https://topolab.ai/tda/docs/references/#kerber-and-rolle-2021), bigraded Betti numbers,
//!   the Hilbert function and the barcode along a line ([32](https://topolab.ai/tda/docs/references/#lesnick-and-wright-2015)), for any one-critical bifiltration and, from the distances alone,
//!   for function-Rips bifiltrations in degrees 0, 1 and 2; multicritical
//!   bifiltrations, the degree-Rips bifiltration and FIReps; the augmented
//!   arrangement, coarsening onto a grid, and RIVET's input files and
//!   built-in functions.
//! * [`representations`]: what is read off a diagram: persistence
//!   landscapes on a grid, persistence images ([1](https://topolab.ai/tda/docs/references/#adams-et-al-2017)) and Betti numbers and curves.
//! * [`boxes`]: the box filtration of a 2D or 3D point cloud ([2](https://topolab.ai/tda/docs/references/#alvarado-gupta-and-krishnamoorthy)): boxes grown step by step by an exact
//!   L-natural-convex solve, the flag complex of their intersection graph
//!   (by the Helly property of boxes, the nerve).
//! * [`ladder`]: persistence modules over the commutative ladder CL(n) over
//!   GF(p): the source-sink interval approximation and the connected
//!   persistence diagram ([26](https://topolab.ai/tda/docs/references/#hiraoka-nakashima-obayashi-and-xu-2023)), and for
//!   `n ≤ 4` the exact decomposition into indecomposables ([18](https://topolab.ai/tda/docs/references/#escolar-and-hiraoka-2016)), all from zigzag persistence of subcomplexes.
//! * [`distances`]: the bottleneck and Wasserstein distances between
//!   persistence diagrams, with an optimal matching: the code of
//!   `topolab-ot`, copied verbatim.
//! * [`ellipsoid`]: local-PCA ellipsoids ([7](https://topolab.ai/tda/docs/references/#canova-et-al)), their pairwise touch radius by a certified dual
//!   solve, and the Rips-type (flag) ellipsoid complex.
//! * [`vineyard`]: persistence vineyards over Z/p ([9](https://topolab.ai/tda/docs/references/#cohen-steiner-edelsbrunner-and-morozov-2006)): the decomposition `D = R U` kept under
//!   transpositions of adjacent cells in linear time each, and the vines of
//!   a straight-line homotopy between filtrations of one complex.
//! * [`voc`]: volume-optimal cycles of (n-1)-homology on triangulations of
//!   convex domains in R^n, by the merge tree of the dual filtration
//!   ([35](https://topolab.ai/tda/docs/references/#obayashi-2018), Section 5).
//!
//! Each persistence function of the npm package has one function here with
//! the same options: [`rips::rips_from_points`],
//! [`persistence::complex_persistence`], [`cubical::cubical_persistence`]
//! (any number of axes), [`geometry::cech::cech_persistence`],
//! [`alpha::alpha_persistence`], [`kfold::order_k_delaunay_mosaic_persistence`],
//! [`ellipsoid::rips_persistence`], [`ellipsoid::cech::persistence`],
//! [`wing::persistence`] and [`boxes::box_filtration_persistence`]. Their
//! steps are public too (a builder, then [`complex::Complex::persistence`]),
//! and the npm and Python packages call those steps, so the three give the
//! same bits.
//!
//! Everything is written from the papers, except [`distances`], whose files
//! are `topolab-ot`'s (its network simplex pivot is derived from LEMON).
//! Filtration values are taken from the input (cubical) or computed in double precision
//! in GUDHI's order (Rips), so the diagrams are bit-identical to GUDHI's.
//!
//! Diagrams contain off-diagonal pairs only (`death > birth`); essential
//! classes have `death = f64::INFINITY`.
#![forbid(unsafe_code)]
#![warn(missing_docs)]

#[cfg(test)]
extern crate self as topolab_tda;

pub mod alpha;
pub mod boxes;
pub mod chromatic_alpha;
pub mod complex;
pub mod cubical;
// Not in the crate's own unit-test build: the copied files' unit tests run in
// topolab-ot, against modules not copied here; tests/distances.rs tests the
// copy as the crate ships it.
#[cfg(not(test))]
pub mod distances;
pub mod ellipsoid;
mod field;
pub mod geometry;
mod grow;
mod heap;
pub mod kfold;
pub mod ladder;
pub mod min_persistence;
pub mod persistence;
mod pivots;
pub mod representations;
pub mod rips;
mod slices;
mod sort;
pub mod triangulation;
pub mod two_parameter;
pub mod vineyard;
pub mod voc;
pub mod wing;
pub mod zigzag;

#[cfg(test)]
mod packed_tests;

pub use field::MAX_MODULUS;

// The files of `distances` copied from ot-core name their siblings from the
// crate root, as in ot-core.
#[cfg(not(test))]
use distances::{emd, error::OtError, util};

use core::fmt;

/// One persistence pair. `death` is `f64::INFINITY` for an essential class.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Pair {
    /// Homology dimension.
    pub dim: u32,
    /// Filtration value at which the class is created.
    pub birth: f64,
    /// Filtration value at which the class is destroyed (`INFINITY` if never).
    pub death: f64,
}

/// Errors reported by the engines. All input validation happens up front;
/// the engines never panic on user input.
#[derive(Clone, Debug, PartialEq, Eq)]
#[non_exhaustive]
pub enum Error {
    /// The input violates a documented precondition.
    /// Invalid input. An argument fails the documented preconditions.
    InvalidInput(String),
    /// The input is valid but exceeds an implementation limit.
    TooLarge(String),
}

impl Error {
    /// Consume a refusal and handle its unprefixed diagnostic by category.
    /// This keeps the distinction between a malformed input and a size
    /// limit available without parsing the text produced by Display.
    pub fn map_message<T>(
        self,
        invalid: impl FnOnce(String) -> T,
        limit: impl FnOnce(String) -> T,
    ) -> T {
        match self {
            Self::InvalidInput(m) => invalid(m),
            Self::TooLarge(m) => limit(m),
        }
    }
}

impl fmt::Display for Error {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Error::InvalidInput(m) => write!(f, "invalid input: {m}"),
            Error::TooLarge(m) => write!(f, "input too large: {m}"),
        }
    }
}

impl std::error::Error for Error {}

/// Flattens pairs to `[dim, birth, death, dim, birth, death, ...]`.
pub fn flatten_pairs(pairs: &[Pair]) -> Vec<f64> {
    let mut out = memory_phase::capacity_vec!(pairs.len() * 3, (pairs.len()) as u64 * 3u64);
    for p in pairs {
        out.push(f64::from(p.dim));
        out.push(p.birth);
        out.push(p.death);
    }
    out
}

/// Sorts pairs by (dimension, birth, death), the canonical order of the
/// tests.
#[cfg(test)]
pub(crate) fn sort_pairs(pairs: &mut [Pair]) {
    pairs.sort_by(|a, b| {
        a.dim
            .cmp(&b.dim)
            .then(a.birth.total_cmp(&b.birth))
            .then(a.death.total_cmp(&b.death))
    });
}

/// The README's examples, run as doctests.
#[cfg(doctest)]
#[doc = include_str!("../README.md")]
pub struct ReadmeDoctests;
