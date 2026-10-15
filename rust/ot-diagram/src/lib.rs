//! Exact distances between persistence diagrams, shared with ot-wasm.
//!
//! Every file of this crate but this one is a verbatim copy of ot-wasm's
//! `crates/ot-core/src/` (the commit and the SHA-256 of each file are in
//! `UPSTREAM.json`): [`persistence`] (the Wasserstein distance `W_q` and the
//! bottleneck distance, with optimal matchings) and what it calls, the
//! network simplex of [`emd`] (its pivot derived from LEMON 1.3.1, Boost
//! Software License 1.0; see that module and `THIRD_PARTY_LICENSES.md`),
//! [`error`] and `util`. `scripts/sync-ot-diagram.mjs --check` (run by
//! `npm test` and CI) fails when a copy differs from the recorded file, and
//! `scripts/sync-ot-diagram.mjs --from <ot-wasm checkout>` copies a newer
//! ot-core. So `diagramWasserstein` and `diagramBottleneck` of
//! `@topolab/tda-wasm` and of `@topolab/ot-wasm` run the same code.
//!
//! One exception until ot-wasm takes it too (`UPSTREAM.json` "ahead"):
//! `persistence.rs` computes its powers with `musl_math::pow` (this
//! workspace's port of musl's `pow`), not `f64::powf`, so that the distance
//! has the same bits natively, on `wasm32-unknown-unknown` and in the
//! Emscripten module.
//!
//! The module tree and the crate attributes below are ot-core's
//! (`crates/ot-core/src/lib.rs`), restricted to these modules.

#![forbid(unsafe_code)]
#![warn(missing_docs)]
// Index loops over row-major slices are deliberate (they read like the
// papers' formulas and autovectorise); `!(x >= 0.0)` is the intended NaN trap.
#![allow(clippy::needless_range_loop, clippy::neg_cmp_op_on_partial_ord)]

pub mod emd;
pub mod error;
pub mod persistence;
// pub(crate) in ot-core; public here so that the helpers only ot-core's
// other solvers call are not dead code in this subset.
#[allow(missing_docs)]
#[doc(hidden)]
pub mod util;

pub use error::OtError;
