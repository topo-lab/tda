//! Persistent homology engines for topolab TDA.
//!
//! * [`rips`]: Vietoris–Rips persistence of a point cloud or a distance
//!   matrix. H0 by union-find; higher dimensions by persistent cohomology with
//!   clearing, implicit coboundaries and apparent/emergent pairs (Bauer,
//!   "Ripser", J. Appl. Comput. Topology 2021), over a filtration refined by
//!   edge rank; optional edge collapse (Boissonnat–Pritam 2020,
//!   Glisse–Pritam 2022) before the higher dimensions. Representatives of
//!   the pairs: cocycles (the cohomology reduction's columns) or cycles (a
//!   homology reduction over the death simplices, de Silva–Morozov–
//!   Vejdemo-Johansson 2011).
//! * [`cubical`]: sublevel-set persistence of 2D images (T- and
//!   V-construction) and 3D volumes (T-construction) by union-find, with
//!   Alexander duality for the top dimension, and a cohomology reduction for
//!   H1 of volumes.
//! * [`complex`]: filtered complexes as flat arrays, without a simplex
//!   tree: flag (Vietoris–Rips) complexes by clique enumeration, explicit
//!   complexes validated and ordered, and the cells of cubical complexes,
//!   all in one documented order, with facets for persistence.
//! * [`persistence`]: the persistence of any filtered cell complex over
//!   Z/p, by homology with the twist or cohomology with clearing (Chen and
//!   Kerber; Bauer), dimension 0 by the elder rule.
//! * [`alpha`]: the weighted alpha complex (3D) and the Delaunay–Čech
//!   complex (dimension 1 to 3) from points to persistence, on the regular
//!   triangulations.
//! * [`geometry`]: the point-cloud geometry of the Čech and witness
//!   complexes: smallest enclosing balls in any dimension, the power sphere,
//!   the nerve of a pairwise graph, the full Čech complex, a kd-tree,
//!   farthest-point sampling and the relaxed weak witness complex.
//! * [`triangulation`]: regular (weighted Delaunay) triangulations with
//!   exact predicates and a consistent symbolic perturbation, under the
//!   weighted alpha, Delaunay–Čech and k-fold cover builders.
//! * [`kfold`]: the k-fold cover (multicover) complex in 3D, the order-k
//!   Delaunay mosaic filtered by the squared radius function (Edelsbrunner
//!   and Osang), on the [`triangulation`].
//! * [`zigzag`]: zigzag persistence over Z/2 by the FastZigzag conversion
//!   (Dey and Hou, ESA 2022) to one ordinary filtration of a cone, reduced
//!   by [`persistence`].
//! * [`two_parameter`]: two-parameter persistent homology over Z/2: minimal
//!   presentations by the bigraded reduction of Lesnick and Wright (2022)
//!   with the lazy queue of Kerber and Rolle (2021), bigraded Betti numbers,
//!   the Hilbert function and the barcode along a line (Lesnick and Wright
//!   2015), for any one-critical bifiltration and, from the distances alone,
//!   for function-Rips bifiltrations in degrees 0, 1 and 2; multicritical
//!   bifiltrations, the degree-Rips bifiltration and FIReps; the augmented
//!   arrangement, coarsening onto a grid, and RIVET's input files and
//!   built-in functions.
//! * [`representations`]: what is read off a diagram: persistence
//!   landscapes on a grid (Bubenik 2015), persistence images (Adams et al.
//!   2017) and Betti numbers and curves.
//! * [`boxes`]: the box filtration of a 2D or 3D point cloud (Alvarado,
//!   Gupta and Krishnamoorthy 2024): boxes grown step by step by an exact
//!   L-natural-convex solve, the flag complex of their intersection graph
//!   (by the Helly property of boxes, the nerve).
//! * [`ladder`]: persistence modules over the commutative ladder CL(n) over
//!   GF(p): the source-sink interval approximation and the connected
//!   persistence diagram (Hiraoka, Nakashima, Obayashi and Xu 2023), and for
//!   `n ≤ 4` the exact decomposition into indecomposables (Escolar and
//!   Hiraoka 2016), all from zigzag persistence of subcomplexes.
//! * [`distances`]: the bottleneck and Wasserstein distances between
//!   persistence diagrams, with an optimal matching: the code of
//!   `topolab-ot`, copied verbatim.
//! * [`ellipsoid`]: local-PCA ellipsoids (Canova, Kališnik, Moser, Rieck
//!   and Žegarac 2024), their pairwise touch radius by a certified dual
//!   solve, and the Rips-type (flag) ellipsoid complex.
//! * [`vineyard`]: persistence vineyards over Z/p (Cohen-Steiner,
//!   Edelsbrunner and Morozov 2006): the decomposition `D = R U` kept under
//!   transpositions of adjacent cells in linear time each, and the vines of
//!   a straight-line homotopy between filtrations of one complex.
//! * [`voc`]: volume-optimal cycles of (n-1)-homology on triangulations of
//!   convex domains in R^n, by the merge tree of the dual filtration
//!   (Obayashi 2018, Section 5).
//!
//! Each persistence function of the npm package has one function here with
//! the same options: [`rips::rips_from_points`],
//! [`persistence::complex_persistence`], [`cubical::cubical_persistence`]
//! (any number of axes), [`geometry::cech::cech_persistence`],
//! [`alpha::alpha_persistence`], [`kfold::kfold_cover_persistence`],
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
    /// Filtration value at which the class is born.
    pub birth: f64,
    /// Filtration value at which the class dies (`INFINITY` if never).
    pub death: f64,
}

/// Errors reported by the engines. All input validation happens up front;
/// the engines never panic on user input.
#[derive(Clone, Debug, PartialEq, Eq)]
#[non_exhaustive]
pub enum Error {
    /// The input violates a documented precondition.
    InvalidInput(String),
    /// The input is valid but exceeds an implementation limit.
    TooLarge(String),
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
