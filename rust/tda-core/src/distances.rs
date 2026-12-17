//! Exact distances between persistence diagrams, with an optimal matching.
//!
//! - [`wasserstein`]: the Wasserstein distance `W_q` with ground metric
//!   `L_p` (`internal_p`): the smallest `(Σ ‖x − σ(x)‖_p^q)^{1/q}` over
//!   partial matchings `σ`, an unmatched point paying its distance to the
//!   diagonal ([15](https://topolab.ai/tda/docs/references/#edelsbrunner-and-harer-2010), VIII.2). The finite points
//!   are a transportation problem with the diagonal as one extra node on
//!   each side, solved exactly by a network simplex whose pivot rule is
//!   derived from LEMON 1.3.1 (Boost Software License 1.0; the crate's
//!   `THIRD_PARTY_LICENSES.md`).
//! - [`bottleneck`]: the bottleneck distance, the smallest `r` with a
//!   matching whose edges are all at most `r` in `L_∞`, unmatched points
//!   within `r` of the diagonal: a search over the candidate values with a
//!   bipartite matching test at each ([30](https://topolab.ai/tda/docs/references/#kerber-morozov-and-nigmetov-2017)).
//!
//! A diagram is a flat slice `[birth, death, birth, death, ...]`; points on
//! the diagonal cost nothing, and essential points (`death = +∞`,
//! `birth = −∞` or both) are matched only among their own kind, the distance
//! being `+∞` when the counts of a kind differ. Both functions return a
//! [`DiagramMatching`]: the distance and the matched index pairs, `None`
//! standing for the diagonal.
//!
//! The files of this module other than this one are copies with localized documentation and diagnostics of the
//! module `persistence` of the crate `topolab-ot` and of the network simplex
//! and helpers it calls, so the distances of `topolab-tda` and `topolab-ot`
//! are one code. Their powers come from [`musl_math`]'s `pow`, so the
//! distance has the same bits natively and in WebAssembly.
//!
//! ```
//! use topolab_tda::distances::{bottleneck, wasserstein};
//!
//! let d = [0.0, 2.0, 1.0, 3.0];
//! let e = [0.0, 2.5];
//! let b = bottleneck(&d, &e)?;
//! assert_eq!(b.distance, 1.0);
//! let w = wasserstein(&d, &e, 1.0, f64::INFINITY)?;
//! assert_eq!(w.distance, 1.5);
//! assert_eq!(w.matching, vec![(Some(0), Some(0)), (Some(1), None)]);
//! # Ok::<(), topolab_tda::distances::DistanceError>(())
//! ```

// The copied files are ot-core's; the lints they allow there are allowed
// here, and the items only ot-core's other solvers call are not dead there.
#[allow(
    dead_code,
    missing_docs,
    clippy::needless_range_loop,
    clippy::neg_cmp_op_on_partial_ord
)]
pub(crate) mod emd;
#[allow(dead_code, missing_docs)]
pub(crate) mod error;
#[allow(
    dead_code,
    clippy::needless_range_loop,
    clippy::neg_cmp_op_on_partial_ord
)]
mod persistence;
#[allow(
    dead_code,
    missing_docs,
    clippy::needless_range_loop,
    clippy::neg_cmp_op_on_partial_ord
)]
pub(crate) mod util;

pub use error::OtError as DistanceError;
pub use persistence::{bottleneck, DiagramMatching, Pair as MatchedPair};

/// Exact q-Wasserstein distance of diagrams D and E with ground norm p.
/// The returned distance already includes the 1/q power.
pub fn wasserstein(
    dgm1: &[f64],
    dgm2: &[f64],
    order: f64,
    internal_p: f64,
) -> Result<DiagramMatching, DistanceError> {
    persistence::wasserstein(dgm1, dgm2, order, internal_p).map_err(|e| match e {
        DistanceError::TooLarge {
            needed,
            unit,
            limit,
            ..
        } => DistanceError::TooLarge {
            what: "distances::wasserstein",
            needed,
            unit,
            limit,
            hint: "Use fewer points or distances::bottleneck.",
        },
        other => other,
    })
}
