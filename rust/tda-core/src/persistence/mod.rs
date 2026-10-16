//! Persistence of an explicit filtered cell complex by boundary-matrix
//! reduction over Z/p: the Rust port of the C++ reducer that was the module's
//! (archive/cpp:test/native/twist_persistence.hpp; 2026-10-11 to 2026-10-16
//! in test/native as the native tests' oracle, now
//! archive/cpp:test/native/twist_persistence.hpp), same pairs, same order,
//! same error texts; main keeps its recorded diagrams
//! (tests/fixtures/persistence/) and GUDHI's
//! (tests/fixtures/persistence_gudhi/).
//!
//! # Input
//!
//! Any [`FilteredCells`]: cells in filtration order `0..num_cells()`, each
//! with a dimension, a value and the indices of its facets, every facet
//! before its coface (anything else is refused); the reducer reduces in the
//! order it is given. A simplicial complex lists the `d + 1` facets of a
//! `d`-simplex, facet `j` omitting the `j`-th vertex in one vertex order
//! fixed for the whole complex, so that `sum_j (-1)^j facet_j` is its
//! boundary; any such order gives the same pairs. The Rust core's
//! [`crate::complex::Complex`] omits the `j`-th vertex of the increasing
//! list (an edge `[a, b]` lists `[b]`, then `[a]`). A view whose
//! [`FilteredCells::is_cell_complex`] is true is a general cell complex
//! (cubical cells, a FastZigzag cone): any number (at least one) of facets
//! per cell of dimension `>= 2`, exactly two vertices per edge, listed so
//! that the same alternating signs give a boundary operator (boundary of
//! boundary zero, which is not checked). [`FlatComplex`] holds the arrays
//! (and views the Rust core's complex, what `persistence(complex)` reduces);
//! [`CubicalView`] views the cells of [`crate::complex::cubical_cells`]
//! (what `cubicalPersistence` reduces for grids neither 2D nor 3D).
//!
//! # Output
//!
//! A [`Diagram`]: one list per dimension, from 0 to the complex's top
//! dimension (empty lists included), as the 0.3 API returns a diagram
//! ([`Diagram::birth_death`] gives its `pairs[d]`). A pair is `(dimension,
//! birth, death)` with the cells that create and destroy the class (indices
//! in the input order; no death cell for an essential class, whose death is
//! `+inf`). Within a dimension the finite pairs come in the order of their
//! death cell, then the essential classes in the order of their birth cell:
//! the C++ reducer's documented order, whose flat list is the lists end to
//! end ([`Diagram::pairs`]). A finite pair is kept only if `value(death) -
//! value(birth) > 0` (that expression, NaN and infinities included): a pair
//! of length zero is a point on the diagonal, not a class.
//!
//! The pairs are those of the index filtration (the cells in the input
//! order, one at a time). For a fixed order that pairing is unique: each
//! cell either creates a class or destroys one, and which class it destroys
//! is determined (Edelsbrunner, Letscher and Zomorodian, "Topological
//! persistence and simplification", Discrete Comput. Geom. 28, 2002;
//! Zomorodian and Carlsson, "Computing persistent homology", Discrete
//! Comput. Geom. 33, 2005, for an arbitrary field). The diagram of the value
//! filtration is that pairing read through the values, with the pairs of
//! length zero left out; it does not depend on how ties among equal values
//! are ordered, the pairing itself does.
//!
//! # Method
//!
//! * Dimension 0: the elder rule (Edelsbrunner and Harer, "Computational
//!   Topology: An Introduction", AMS 2010, section VII.1), by union-find
//!   over the vertices. A vertex creates a component. An edge whose
//!   endpoints are in different components merges them, and the YOUNGER of
//!   the two dies: the one whose oldest vertex comes later in the
//!   filtration order; its class is the pair (that oldest vertex, the edge).
//!   An edge whose endpoints are already connected creates a 1-cycle. The
//!   components left at the end are the essential classes of dimension 0,
//!   born at their oldest vertices.
//! * Dimensions `>= 1`, [`persistence_diagram`]: the standard column
//!   reduction with the twist (clearing) optimisation of Chao Chen and
//!   Michael Kerber, "Persistent homology computation with a twist", 27th
//!   European Workshop on Computational Geometry (EuroCG), 2011, pp. 197-200:
//!   columns are reduced by decreasing dimension, and a column whose cell is
//!   already the pivot of a reduced column one dimension up is zero and is
//!   skipped.
//! * Dimensions `>= 1`, [`persistence_diagram_cohomology`]: the coboundary
//!   matrices, by increasing dimension, with clearing from below and the
//!   columns taken youngest first (Bauer, "Ripser: efficient computation of
//!   Vietoris–Rips persistence barcodes", J. Appl. Comput. Topology 2021);
//!   the same pairing by the duality of de Silva, Morozov and
//!   Vejdemo-Johansson ("Dualities in persistent (co)homology", Inverse
//!   Problems 27, 2011).
//! * [`persistence_diagram_auto`] picks cohomology when the top dimension
//!   has more cells than the one below ([`top_outnumbers_below`]), homology
//!   otherwise; all three give the same pairs in the same order.
//!
//! No allocation per cell in the reduction loops; the reduced columns of one
//! dimension are held at a time (the cohomology reduction also holds the
//! cofacet lists of the whole complex, one 32-bit index per facet
//! incidence).
//!
//! # The coefficient field
//!
//! Z/p for every prime `p` up to 2^31 - 1 ([`crate::MAX_MODULUS`]), the
//! field given as an `i32` as the C++ takes an `int`: the crate's field
//! arithmetic (`crate::field`: Z/2 without coefficients, products in 64
//! bits, inverses from a table below 2^16 and from Fermat's `a^(p - 2)`
//! above), generic over Z/2 and Z/p as the Rips engine is.
//!
//! # Errors
//!
//! `Error::InvalidInput` whose text is the C++ `std::invalid_argument`'s:
//! "coefficient field must be a prime, got {p}" (checked first, before the
//! complex is looked at), "filtered complex: cell {k} of dimension {d} lists
//! {m} facets", "filtered complex: a facet of cell {k} does not precede it
//! in the filtration order", "filtered complex: edge {k} lists cell {v},
//! which is not a vertex, as a facet", raised in the order the C++ raises
//! them. Each reduction checks what it reads when it reads it, as the C++
//! does: homology reads every edge first, then the cells of each dimension
//! from the top down and never the boundary of a cleared cell; cohomology
//! reads every boundary, then every edge's vertices. The two can therefore
//! name different cells, or one refuse what the other reduces, on an input
//! with errors.
//!
//! # Differences from the C++
//!
//! Two checks the C++ does not make, on inputs that no simplicial complex,
//! cubical complex or cone has. Each is made where the C++ would first
//! reduce with the offending cell, after every C++ check made up to that
//! point (homology: when it reads the cell, after its count and order;
//! cohomology: after the edges' vertices, before reducing), so an input that
//! fails a C++ check by then gets the C++ text. Past that point the C++
//! reduces with the cell and may return meaningless pairs, loop, or fail a
//! check on a later cell; the Rust refuses the earlier cell:
//!
//! * A facet of the wrong dimension (a cell of dimension `d >= 2` listing
//!   anything but a `(d-1)`-cell): "filtered complex: cell {k} of dimension
//!   {d} lists cell {f}, of dimension {e}, as a facet". The C++ reduces a
//!   meaningless column, whose rows can hold pivot entries set in another
//!   dimension's column store (an out-of-range read there).
//! * A facet listed twice by a cell of dimension `d >= 2`: "filtered
//!   complex: cell {k} of dimension {d} lists cell {f} more than once as a
//!   facet" (`f` the smallest such facet). The C++ sorts the column without
//!   merging the repeated rows, so a pivot can stop cancelling, and the
//!   reduction then loops forever (reproduced over Z/2 and Z/3). An edge may
//!   still list one vertex twice (a loop: it closes a cycle).
//!
//! A trusted view ([`FilteredCells::is_trusted`]: the views of what the Rust
//! core builds itself, which cannot hold either) skips both checks.
//!
//! And:
//!
//! * A view hands over its facets as a slice, so a simplicial cell listing
//!   more than `top + 1` facets is counted (the C++ text) instead of being
//!   copied past a buffer of `top + 1` entries.
//! * The views check their own arrays ([`FlatComplex`], [`CubicalView`]);
//!   allocation failures of the per-cell arrays are `Error::TooLarge`.

mod cubical;
mod diagram;
mod flat;
mod reduce;

pub use cubical::CubicalView;
pub use diagram::{Diagram, DiagramPair};
pub use flat::FlatComplex;
pub use reduce::{
    persistence_diagram, persistence_diagram_auto, persistence_diagram_cohomology,
    top_outnumbers_below, validate_coefficient_field,
};

/// A filtered cell complex as the reducers read it (the C++ reducer's
/// `Complex` concept): cells `0..num_cells()` in filtration order.
pub trait FilteredCells {
    /// Number of cells.
    fn num_cells(&self) -> u32;

    /// Dimension of cell `k` (any a `u32` holds: a zigzag's cone can go past
    /// 255).
    fn dimension(&self, k: u32) -> u32;

    /// Filtration value of cell `k`.
    fn value(&self, k: u32) -> f64;

    /// The facets of cell `k` (asked only for dimensions `>= 1`), as cell
    /// indices, facet `j` carrying the sign `(-1)^j`; the same list every
    /// time. A view that stores them returns its own slice; one that
    /// computes them fills `buf` and returns it.
    fn facets<'a>(&'a self, k: u32, buf: &'a mut Vec<u32>) -> &'a [u32];

    /// Whether this is a general cell complex (two facets per edge, at least
    /// one per cell above) rather than a simplicial one (`d + 1` facets per
    /// `d`-simplex): the C++ `is_cell_complex`, there a view with
    /// `max_boundary_size()`.
    fn is_cell_complex(&self) -> bool {
        false
    }

    /// Whether the view guarantees what the two checks of this port that
    /// the C++ does not make look for: every facet of a cell of dimension
    /// `d >= 2` has dimension `d - 1`, and no such cell lists a facet twice.
    /// False (both checks made) by default; true for the views of what the
    /// Rust core builds itself ([`FlatComplex::from_complex`] and its
    /// prefixes, [`CubicalView`]), which then reduce exactly as the C++
    /// does. The checks the C++ makes (facet counts, facets before their
    /// coface, an edge's two vertices) are made either way. A view that
    /// claims this wrongly can make the reduction panic or return
    /// meaningless pairs (from a stale pivot entry, where the C++ reads out
    /// of range) or loop forever (on a repeated row, as the C++ does).
    fn is_trusted(&self) -> bool {
        false
    }
}
