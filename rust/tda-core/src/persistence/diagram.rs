//! The reducer's output: the diagram one list per dimension (the 0.3 API's
//! shape), each list in the documented order.

use crate::Pair;

/// One pair of the diagram, with the cells that create and destroy the
/// class (indices in the input order). An essential class has
/// `death = f64::INFINITY` and no death cell. (The C++ `DiagramPair`, its
/// `kNoSimplex` death simplex as `None`.)
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct DiagramPair {
    /// Homology dimension.
    pub dimension: u32,
    /// The value of the birth cell.
    pub birth: f64,
    /// The value of the death cell, or `f64::INFINITY` for an essential class.
    pub death: f64,
    /// The cell that creates the class.
    pub birth_cell: u32,
    /// The cell that destroys it; `None` for an essential class.
    pub death_cell: Option<u32>,
}

/// A persistence diagram, one list per dimension of the complex, from 0 to
/// its top dimension, empty ones included (none for an empty complex). Each
/// list is in the documented order: the finite pairs in the order of their
/// death cell, then the essential classes in the order of their birth cell.
/// The lists end to end are the C++ reducer's flat list.
#[derive(Clone, Debug, Default, PartialEq)]
pub struct Diagram {
    /// Every pair, dimension 0 first.
    pairs: Vec<DiagramPair>,
    /// `starts[d]..starts[d + 1]` are the pairs of dimension `d`; empty for
    /// an empty complex, `top + 2` entries otherwise.
    starts: Vec<usize>,
}

impl Diagram {
    pub(crate) fn from_parts(pairs: Vec<DiagramPair>, starts: Vec<usize>) -> Diagram {
        debug_assert!(
            starts.is_empty() || (starts[0] == 0 && starts[starts.len() - 1] == pairs.len())
        );
        debug_assert!(starts.windows(2).all(|w| w[0] <= w[1]));
        Diagram { pairs, starts }
    }

    /// Number of dimensions: the complex's top dimension plus one (0 for an
    /// empty complex).
    pub fn num_dimensions(&self) -> usize {
        self.starts.len().saturating_sub(1)
    }

    /// The pairs of dimension `d` (empty past the top dimension).
    pub fn dimension(&self, d: usize) -> &[DiagramPair] {
        if d < self.num_dimensions() {
            &self.pairs[self.starts[d]..self.starts[d + 1]]
        } else {
            &[]
        }
    }

    /// The lists of dimensions 0 to the top one.
    pub fn dimensions(&self) -> impl ExactSizeIterator<Item = &[DiagramPair]> + '_ {
        self.starts.windows(2).map(move |w| &self.pairs[w[0]..w[1]])
    }

    /// Dimension `d` as `[birth, death, birth, death, ...]`, in its list's
    /// order: the API's `pairs[d]` (empty past the top dimension).
    pub fn birth_death(&self, d: usize) -> Vec<f64> {
        self.dimension(d)
            .iter()
            .flat_map(|p| [p.birth, p.death])
            .collect()
    }

    /// Every pair, the lists of dimensions 0 to the top one end to end.
    pub fn pairs(&self) -> &[DiagramPair] {
        &self.pairs
    }

    /// Number of pairs, every dimension.
    pub fn len(&self) -> usize {
        self.pairs.len()
    }

    /// Whether there is no pair (only for an empty complex).
    pub fn is_empty(&self) -> bool {
        self.pairs.is_empty()
    }

    /// The pairs as `(dimension, birth, death)`, the crate's [`Pair`].
    pub fn to_pairs(&self) -> Vec<Pair> {
        self.pairs
            .iter()
            .map(|p| Pair {
                dim: p.dimension,
                birth: p.birth,
                death: p.death,
            })
            .collect()
    }
}
