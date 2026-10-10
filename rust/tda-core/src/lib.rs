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
//! * [`diagram`]: exact distances between persistence diagrams, the
//!   Wasserstein distance `W_q` (network simplex on the diagonal-augmented
//!   transport problem) and the bottleneck distance (k-d tree augmenting
//!   paths over the candidate values), ported from ot-wasm.
//!
//! Everything is written from the papers, except the network simplex pivot
//! of the Wasserstein distance, which is derived from LEMON 1.3.1 (Boost
//! Software License 1.0; see `diagram/emd.rs`). Filtration values are taken
//! from the input (cubical) or computed in double precision in GUDHI's order
//! (Rips), so the diagrams are bit-identical to GUDHI's.
//!
//! Diagrams contain off-diagonal pairs only (`death > birth`); essential
//! classes have `death = f64::INFINITY`.
#![forbid(unsafe_code)]
#![warn(missing_docs)]

pub mod complex;
pub mod cubical;
pub mod diagram;
mod field;
mod heap;
mod pivots;
pub mod rips;
mod sort;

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

/// Errors reported by the engines. All input validation happens up front;
/// the engines never panic on user input.
#[derive(Clone, Debug, PartialEq, Eq)]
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
    let mut out = Vec::with_capacity(pairs.len() * 3);
    for p in pairs {
        out.push(f64::from(p.dim));
        out.push(p.birth);
        out.push(p.death);
    }
    out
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
