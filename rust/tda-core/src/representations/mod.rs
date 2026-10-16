//! What is read off a persistence diagram of one homology dimension, or of
//! several: landscapes ([`landscape`]), images ([`image`]) and Betti numbers
//! and curves ([`betti`]).
//!
//! The Rust port of the module's last representation engines: the landscape
//! kernel and the image loop of `persistenceImageFlat` (both, from
//! 2026-10-15, in `archive/cpp:test/native/representations_reference.hpp`,
//! the oracle of the native differential test, which is
//! `archive/cpp:test/native/representations_reference.hpp` since 2026-10-16,
//! with their recorded outputs kept as fixtures; the bindings are
//! `persistence_landscape` and `persistence_image` in
//! `rust/tda-wasm/src/api.rs`), and the Betti numbers and curves that
//! `src/diagram.ts` computed in TypeScript. The results are those of the code
//! they replace, bit for bit: every landscape value is one tent
//! `min(t - b, d - t)` (an order statistic of values that do not depend on the order of the
//! work), every Betti number a count, and every image pixel the sum of its
//! terms in the order the C++ added them (pair by pair, in the input order).
//!
//! Pairs are flat `[birth, death, ...]` slices of `f64`. The TypeScript
//! wrapper checks every argument first, with the messages of the API; the
//! checks here repeat them (so that nothing reaches the engines unchecked)
//! with short texts of their own.

// `!(a < b)` is deliberate wherever it is written: it is true for NaN, as
// in the code ported (and the checks refuse NaN with it).
#![allow(clippy::neg_cmp_op_on_partial_ord)]

pub mod betti;
pub mod image;
pub mod landscape;

use crate::Error;

/// The most values a landscape or an image returns: 2^27 doubles, 1 GiB.
pub const MAX_VALUES: usize = 1 << 27;

/// The pairs a landscape or an image reads: an even length, every birth
/// finite, every death at least the birth or `+inf` (no NaN).
pub(crate) fn check_pairs(pairs: &[f64]) -> Result<(), Error> {
    if pairs.len() % 2 != 0 {
        return Err(Error::InvalidInput(format!(
            "pairs must hold [birth, death] pairs (an even length), got length {}",
            pairs.len()
        )));
    }
    for (k, p) in pairs.chunks_exact(2).enumerate() {
        let (b, d) = (p[0], p[1]);
        if !b.is_finite() || !(d >= b) {
            return Err(Error::InvalidInput(format!(
                "pair {k} = ({b}, {d}) needs a finite birth and death >= birth or +inf"
            )));
        }
    }
    Ok(())
}
