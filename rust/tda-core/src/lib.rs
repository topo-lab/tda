//! Persistent homology engines for tda-wasm.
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
//!   triangulations, ported operation for operation from the C++ they
//!   replaced.
//! * [`geometry`]: the point-cloud geometry of the Čech and witness
//!   complexes: smallest enclosing balls in any dimension, the power sphere,
//!   the nerve of a pairwise graph, the full Čech complex, a kd-tree,
//!   farthest-point sampling and the relaxed weak witness complex, ported
//!   operation for operation from the C++ they replaced.
//! * [`triangulation`]: regular (weighted Delaunay) triangulations with
//!   exact predicates and a consistent symbolic perturbation, under the
//!   weighted alpha, Delaunay–Čech and k-fold cover builders.
//! * [`kfold`]: the k-fold cover (multicover) complex in 3D, the order-k
//!   Delaunay mosaic filtered by the squared radius function (Edelsbrunner
//!   and Osang), on the [`triangulation`].
//! * [`zigzag`]: zigzag persistence over Z/2 by the FastZigzag conversion
//!   (Dey and Hou, ESA 2022) to one ordinary filtration of a cone, reduced
//!   by [`persistence`].
//! * [`mapper`]: the Mapper graph (Singh, Mémoli and Carlsson 2007) of a
//!   point cloud under a scalar lens and a one-dimensional interval cover.
//! * [`representations`]: what is read off a diagram: persistence
//!   landscapes on a grid (Bubenik 2015), persistence images (Adams et al.
//!   2017) and Betti numbers and curves.
//! * [`boxes`]: the box filtration of a 2D or 3D point cloud (Alvarado,
//!   Gupta and Krishnamoorthy 2024): boxes grown step by step by an exact
//!   L-natural-convex solve, the flag complex of their intersection graph
//!   (by the Helly property of boxes, the nerve).
//! * [`ellipsoid`]: local-PCA ellipsoids (Canova, Kališnik, Moser, Rieck
//!   and Žegarac 2024), their pairwise touch radius by a certified dual
//!   solve, and the Rips-type (flag) ellipsoid complex.
//! * [`voc`]: volume-optimal cycles of (n-1)-homology on triangulations of
//!   convex domains in R^n, by the merge tree of the dual filtration
//!   (Obayashi 2018, Section 5).
//!
//! Everything is written from the papers. The distances between persistence
//! diagrams are not here: they are ot-wasm's, copied verbatim into the crate
//! `ot-diagram` (rust/ot-diagram), which `tda-wasm` calls. Filtration
//! values are taken from the input (cubical) or computed in double precision
//! in GUDHI's order (Rips), so the diagrams are bit-identical to GUDHI's.
//!
//! Diagrams contain off-diagonal pairs only (`death > birth`); essential
//! classes have `death = f64::INFINITY`.
#![forbid(unsafe_code)]
#![warn(missing_docs)]

#[cfg(test)]
extern crate self as tda_core;

pub mod alpha;
pub mod boxes;
pub mod complex;
pub mod coupled_alpha;
pub mod cubical;
pub mod ellipsoid;
mod field;
pub mod geometry;
mod heap;
pub mod kfold;
pub mod mapper;
mod memory;
pub mod min_persistence;
pub mod persistence;
mod pivots;
pub mod representations;
pub mod rips;
mod slices;
mod sort;
pub mod triangulation;
pub mod voc;
pub mod wing;
pub mod zigzag;

pub use field::MAX_MODULUS;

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

/// Allocation metadata stored without allocating a diagnostic string.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct AllocationFailure {
    /// Structure being reserved.
    pub phase: &'static str,
    /// Requested buffer capacity in bytes, saturated on arithmetic overflow.
    pub requested_bytes: usize,
}

/// Errors reported by the engines. All input validation happens up front;
/// the engines never panic on user input.
#[derive(Clone, Debug, PartialEq, Eq)]
pub enum Error {
    /// A reservation failed. Constructing this variant allocates nothing.
    Allocation(AllocationFailure),
    /// The input violates a documented precondition.
    InvalidInput(String),
    /// The input is valid but exceeds an implementation limit.
    TooLarge(String),
}

impl fmt::Display for Error {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Error::Allocation(a) => write!(f, "allocation failed: phase={}; requested {} bytes; use fewer points or cells, or a smaller threshold or dimension", a.phase, a.requested_bytes),
            Error::InvalidInput(m) => write!(f, "invalid input: {m}"),
            Error::TooLarge(m) => write!(f, "input too large: {m}"),
        }
    }
}

impl std::error::Error for Error {}

/// Flattens pairs to `[dim, birth, death, dim, birth, death, ...]`.
pub fn flatten_pairs(pairs: &[Pair]) -> Vec<f64> {
    let mut out = Vec::with_capacity(pairs.len() * 3);
    for p in pairs {
        out.push(f64::from(p.dim));
        out.push(p.birth);
        out.push(p.death);
    }
    out
}

/// Fallible form of [`flatten_pairs`], used by the bindings.
pub fn try_flatten_pairs(pairs: &[Pair]) -> Result<Vec<f64>, Error> {
    let mut out = memory::capacity(pairs.len().saturating_mul(3))?;
    for p in pairs {
        out.extend_from_slice(&[f64::from(p.dim), p.birth, p.death]);
    }
    Ok(out)
}

/// Sorts pairs by (dimension, birth, death), the canonical order used by the
/// tests and fixtures. Not called by the engines themselves.
pub fn sort_pairs(pairs: &mut [Pair]) {
    pairs.sort_by(|a, b| {
        a.dim
            .cmp(&b.dim)
            .then(a.birth.total_cmp(&b.birth))
            .then(a.death.total_cmp(&b.death))
    });
}
