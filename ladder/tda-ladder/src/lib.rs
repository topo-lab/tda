//! Persistence modules over the commutative ladder CL(n), computed from data.
//!
//! The engine takes a *ladder filtration* — a simplicial complex whose every
//! simplex carries the column at which it enters the lower row and the column
//! at which it enters the upper row — and computes, over GF(p):
//!
//! - for CL(n), `n ≤ 4`, the exact indecomposable decomposition of `H_q`: on
//!   CL(4) the multiplicity of each of the 76 indecomposables (55 intervals,
//!   21 non-intervals), from the ranks of 76 alternating zigzag courses; CL(1)
//!   to CL(3) by extension by zero into CL(4) ([`cl4`]);
//! - for CL(n), the source-sink interval approximation and its connected
//!   persistence diagram ([`approx`]).
//!
//! Both only ever compute zigzag persistence of subcomplexes of the input
//! ([`zigzag`]); the representation of CL(n) itself is never formed on that
//! path. The explicit representation exists separately ([`homology`],
//! [`repr`]) as an independent oracle and for modules given by matrices.
//!
//! The mathematics is from Hiraoka, Nakashima, Obayashi and Xu, "Refinement
//! of Interval Approximations for Fully Commutative Quivers",
//! arXiv:2310.03649; Escolar and Hiraoka, "Persistence modules on commutative
//! ladders of finite type", arXiv:1404.7588; Dey, Kim and Mémoli, "Computing
//! generalized rank invariants for 2-parameter persistence modules via zigzag
//! persistence and its applications", arXiv:2111.15058; and Dey and Hou,
//! "Fast computation of zigzag persistence", arXiv:2204.11080. The zigzag
//! conversion is ported from this package's C++
//! (`archive/cpp:test/native/zigzag_fast.hpp`, 2026-10-11 to 2026-10-16
//! `archive/cpp:test/native/zigzag_fast.hpp`, the oracle of the main module's
//! own Rust port, `rust/tda-core/src/zigzag.rs`, and now
//! `archive/cpp:test/native/zigzag_fast.hpp`; its recorded outputs,
//! `rust/tda-core/tests/fixtures/zigzag/cases.txt`, stay on main), which was
//! written from the Dey–Hou paper after reading Dionysus 2's `zigzag-cone.h`
//! (BSD-3) as prior art; its read-back follows that header's value
//! convention. No code from any implementation of those papers is copied.

#![forbid(unsafe_code)]

pub mod approx;
pub mod brick_search;
pub mod cl4;
// Generated files: kept byte-for-byte as their generators write them.
#[rustfmt::skip]
mod cl4_data;
#[rustfmt::skip]
mod cl4_universal;
pub mod complex;
pub mod courses;
pub mod error;
pub mod exact;
pub mod field;
pub mod homology;
pub mod ladder;
pub mod linalg;
pub mod models;
pub mod repr;
pub mod rng;
pub mod zigzag;

pub use error::LadderError;
pub use field::Field;
pub use ladder::{Interval, Vertex};
