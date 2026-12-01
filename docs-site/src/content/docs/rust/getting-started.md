---
title: Getting started (Rust)
description: Add the crate topolab-tda, compute a first diagram, read its errors, and find the Rust function behind each npm function.
---

## Install

```bash
cargo add topolab-tda
```

The crate is `topolab-tda` 0.1.0, imported as `topolab_tda`. It needs Rust 1.85 or later (its `rust-version`), edition 2021. It is pure Rust (`#![forbid(unsafe_code)]`); its dependencies are two small crates of its own (`topolab-memory-phase`, `topolab-musl-math`) and `libm`. It is the engine the npm package `@topolab/tda` 0.4.0 and the Python package `topolab-tda` 0.1.0 call: the same code, compiled natively. The reference of every public item is on [docs.rs](https://docs.rs/topolab-tda).

## First computation

The twin of the [JavaScript](/getting-started/#first-computation) and [Python](/python/getting-started/#first-computation) first computations: the Rips diagram of the corners of a unit square.

```rust
use topolab_tda::rips::{rips_from_points, RipsOptions};

// The corners of a unit square, row-major (x, y). The four components merge as the edges
// appear at distance 1; the loop they close is created then and is filled at the diagonal, 2^(1/2).
let points = [0.0, 0.0, 1.0, 0.0, 1.0, 1.0, 0.0, 1.0];
let pairs = rips_from_points(&points, 2, &RipsOptions::default())?;

// (dimension, birth, death) of each pair.
let rows: Vec<(u32, f64, f64)> = pairs.iter().map(|p| (p.dim, p.birth, p.death)).collect();
println!("{rows:?}");
// [(0, 0.0, 1.0), (0, 0.0, 1.0), (0, 0.0, 1.0), (0, 0.0, inf), (1, 1.0, 1.4142135623730951)]
```

A diagram is a `Vec<Pair>`, `Pair { dim, birth, death }`, with `death > birth`: pairs of length zero are left out. A class that still persists at the end of the computed filtration has `death = f64::INFINITY`. Rips values are edge lengths, twice the radius of the balls (see [Filtrations and scales](/concepts/filtrations-and-scales/)). `RipsOptions::default()` is the npm defaults: no cutoff (`threshold: f64::INFINITY`), H0 and H1 (`max_dim: 1`), Z/2 (`modulus: 2`), edge collapse when it applies.

## Conventions

- Point clouds are flat slices, row-major, with the dimension beside them (`&[f64]` and `d`); a distance matrix is its `n × n` entries row-major with `n` (`rips_from_distance_matrix`).
- Images are row-major with x fastest, the width and height given apart: `cubical_2d(values, width, height, construction)`. The npm and Python packages take NumPy's axis order and reverse it.
- Complexes are the three arrays of the npm `Complex` (`vertices`, `offsets`, `values`), validated into `topolab_tda::complex::Complex`; diagrams of a complex are `topolab_tda::persistence::Diagram`, one list per dimension.
- Coefficients are Z/p for every prime p up to 2^31 − 1 (`MAX_MODULUS`); zigzag and two-parameter persistence are over Z/2.

## Errors

The engines return `Result<_, topolab_tda::Error>`:

| Variant | Displayed as | When |
|---|---|---|
| `Error::InvalidInput(message)` | `invalid input: …` | the input violates a documented precondition |
| `Error::TooLarge(message)` | `input too large: …` | the input is valid but exceeds an implementation limit |

The enum is `#[non_exhaustive]` and implements `std::error::Error`. The crate's documentation says that all input validation happens up front and that the engines do not panic on user input. The npm and Python packages pass these messages on, in a `RangeError` and a `ValueError`. A few builders return an error type of their own (`ellipsoid::Error`, `boxes::Error`, `coupled_alpha::CoupledAlphaError`); each implements `Display`.

```rust
use topolab_tda::complex::Complex;
use topolab_tda::Error;

// An edge without its vertices: the complex is not closed.
let e = Complex::from_flat(&[0, 1], &[0, 2], &[0.0]).unwrap_err();
println!("{e}"); // invalid input: the complex is not closed: simplex 0 [0, 1] has the vertex 0, which is not a simplex of the complex
println!("{}", matches!(e, Error::InvalidInput(_))); // true
```

## Persistence of a complex, an image and a zigzag

The npm `persistence` is three calls: validate the complex, view it as a filtration of cells, reduce it.

```rust
use topolab_tda::complex::Complex;
use topolab_tda::persistence::{persistence_diagram_auto, FlatComplex};

// A hollow triangle: three vertices at 0, edges at 1, 2 and 3.
let vertices = [0, 1, 2, 0, 1, 1, 2, 0, 2];
let offsets = [0, 1, 2, 3, 5, 7, 9];
let values = [0.0, 0.0, 0.0, 1.0, 2.0, 3.0];
let mut complex = Complex::from_flat(&vertices, &offsets, &values)?;
let cells = FlatComplex::from_complex(&mut complex)?;
let diagram = persistence_diagram_auto(&cells, 2)?;

println!("{:?}", diagram.birth_death(0)); // [0.0, 1.0, 0.0, 2.0, 0.0, inf]
println!("{:?}", diagram.birth_death(1)); // [3.0, inf]
```

```rust
use topolab_tda::cubical::{cubical_2d, Construction};

// 3 rows, 5 columns: a frame at 0 around two pixels at 9.
let values = [
    0.0, 0.0, 0.0, 0.0, 0.0,
    0.0, 9.0, 0.0, 9.0, 0.0,
    0.0, 0.0, 0.0, 0.0, 0.0,
];
let pairs = cubical_2d(&values, 5, 3, Construction::T)?;
let h1: Vec<(f64, f64)> = pairs.iter().filter(|p| p.dim == 1).map(|p| (p.birth, p.death)).collect();
println!("{h1:?}"); // [(0.0, 9.0), (0.0, 9.0)]
```

```rust
use topolab_tda::zigzag::zigzag_persistence;

// Records [kind, cell, dim, value, boundary length, boundary...], kind 0 inserts and 1 removes:
// vertex 0 at 0.0, vertex 1 at 0.1, the edge {0, 1} at 0.2, the edge removed at 0.5.
let records = [
    0.0, 0.0, 0.0, 0.0, 0.0,
    0.0, 1.0, 0.0, 0.1, 0.0,
    0.0, 2.0, 1.0, 0.2, 2.0, 0.0, 1.0,
    1.0, 2.0, 0.0, 0.5, 0.0,
];
let z = zigzag_persistence(&records, true)?;
// [dim, birth, death] per bar, on the operations' values.
println!("{:?}", z.values.unwrap()); // [0.0, 0.1, 0.2, 0.0, 0.0, inf, 0.0, 0.5, inf]
```

## npm, Python and Rust

Each npm function, its Python name, and the public Rust items the WebAssembly build calls for it. A function marked "in steps" has no single Rust function: the npm package calls the items listed in turn. The paths are relative to `topolab_tda`.

| npm (`@topolab/tda`) | Python (`topolab_tda`) | Rust (`topolab_tda::…`) |
|---|---|---|
| `load`, `unload`, `isLoaded` | none: importing loads the module | none |
| `version` | `version` | none (the crate's version is Cargo's) |
| `pointCloud`, `materialize`, `flatten` | `point_cloud`, `materialize`, `flatten` | npm and Python only: data conversions |
| `ripsComplex` | `rips_complex` | `complex::Complex::flag_from_points`, `Complex::flag_from_matrix` |
| `cechComplex` | `cech_complex` | `geometry::cech::cech_complex_checked` |
| `delaunayCechComplex` | `delaunay_cech_complex` | `alpha::delaunay_cech_bulk`, `alpha::delaunay_cech_bulk_flat` (with `flatTolerance`), then `Bulk::flat` |
| `alphaComplex` | `alpha_complex` | `alpha::alpha_bulk`, `alpha::alpha_bulk_flat` (with `flatTolerance`), then `Bulk::flat` |
| `coupledAlphaComplex` | `coupled_alpha_complex` | `coupled_alpha::coupled_alpha_complex_2d` |
| `witnessComplex` | `witness_complex` | `geometry::witness::witness_complex_checked` |
| `kFoldCoverComplex` | `k_fold_cover_complex` | `kfold::kfold_cover` |
| `ellipsoidRipsComplex` | `ellipsoid_rips_complex` | `ellipsoid::rips_complex` |
| `ellipsoidCechComplex` | `ellipsoid_cech_complex` | `ellipsoid::cech::complex` |
| `wingComplex` | `wing_complex` | `wing::complex` |
| `boxFiltration` | `box_filtration` | `boxes::box_filtration` |
| `cubicalComplex` | `cubical_complex` | `complex::cubical_cells` |
| `ellipsoids` | `ellipsoids` | `ellipsoid::geometry` |
| `wings` | `wings` | `wing::geometry` |
| `persistence` | `persistence` | in steps: `complex::Complex::from_flat`, `persistence::FlatComplex::from_complex`, `persistence::persistence_diagram_auto` |
| `ripsPersistence` | `rips_persistence` | `rips::rips_from_points`, `rips::rips_from_distance_matrix`; with representatives `rips::rips_representatives_from_points`, `rips::rips_representatives_from_distance_matrix` |
| `cechPersistence` | `cech_persistence` | in steps: in dimensions 1 to 3 `alpha::delaunay_cech_bulk` and `Bulk::persistence`; otherwise `geometry::cech::cech_complex_checked`, then as `persistence` |
| `alphaPersistence` | `alpha_persistence` | in steps: `alpha::alpha_bulk` (or `alpha_bulk_flat`), `Bulk::persistence` |
| `kFoldCoverPersistence` | `k_fold_cover_persistence` | in steps: `kfold::kfold_cover`, then as `persistence` |
| `ellipsoidRipsPersistence` | `ellipsoid_rips_persistence` | in steps: `ellipsoid::rips_complex`, then as `persistence` |
| `ellipsoidCechPersistence` | `ellipsoid_cech_persistence` | in steps: `ellipsoid::cech::complex`, then as `persistence` |
| `wingPersistence` | `wing_persistence` | in steps: `wing::complex`, then as `persistence` |
| `boxFiltrationPersistence` | `box_filtration_persistence` | in steps: `boxes::box_filtration`, then as `persistence` |
| `cubicalPersistence` | `cubical_persistence` | `cubical::cubical_2d`, `cubical::cubical_3d`; other numbers of axes in steps: `complex::cubical_cells`, `persistence::CubicalView`, `persistence::persistence_diagram_auto` |
| `zigzagPersistence` | `zigzag_persistence` | `zigzag::zigzag_persistence` |
| `insertOp`, `removeOp` | `insert_op`, `remove_op` | npm and Python only: the records of `zigzag::zigzag_persistence` |
| `vineyard` | `vineyard` | `vineyard::simplicial_vineyard` |
| `cubicalVineyard` | `cubical_vineyard` | `vineyard::cubical_vineyard` |
| `ripsVineyard` | `rips_vineyard` | `vineyard::rips_vineyard` |
| `volumeOptimalCycles` | `volume_optimal_cycles` | `voc::volume_optimal_cycles`, `voc::volume_optimal_cycle` (one pair), on `voc::Simplices` |
| `bettiNumbers`, `bettiCurve` | `betti_numbers`, `betti_curve` | `representations::betti::betti_curves` |
| `persistenceLandscape` | `persistence_landscape` | `representations::landscape::landscape` |
| `persistenceImage` | `persistence_image` | `representations::image::image`, `representations::image::auto_bounds` |
| `diagramWasserstein`, `diagramBottleneck` | `diagram_wasserstein`, `diagram_bottleneck` | npm and Python only: in Rust, the crate [`topolab-ot`](https://crates.io/crates/topolab-ot) |
| `functionRipsPresentation` | `function_rips_presentation` | `two_parameter::function_rips_presentation_points`, `function_rips_presentation_matrix` |
| `degreeRipsPresentation` | `degree_rips_presentation` | `two_parameter::degree_rips_presentation_points`, `degree_rips_presentation_matrix` |
| `bifiltrationPresentation` | `bifiltration_presentation` | `two_parameter::Bifiltration`, `MulticriticalBifiltration`, each with `minimal_presentation` |
| `bigradedBetti` | `bigraded_betti` | `two_parameter::Presentation::betti`, `Presentation::hilbert_function` |
| `fiberedBarcode` | `fibered_barcode` | `two_parameter::Presentation::slice`, on a `Line` (`Line::new`, `Line::from_angle`) |
| `coarsenPresentation` | `coarsen_presentation` | `two_parameter::Presentation::coarsen_bins` |
| `firepPresentation` | `firep_presentation` | `two_parameter::minimal_presentation`, on a `Firep` |
| `parseRivetInput` | `parse_rivet_input` | `two_parameter::parse_rivet_input` |
| `rivetPresentation` | `rivet_presentation` | `two_parameter::rivet_presentation` |
| `prepareComplex` (`/experimental`) | `experimental.prepare_complex` | in steps: `complex::Complex::from_flat`, then per query as `persistence` |
| `augmentedArrangement` (`/experimental`) | `experimental.augmented_arrangement` | `two_parameter::Arrangement` (`Presentation::arrangement`), `Arrangement::barcodes` |
| every function of `@topolab/tda/ladder` | `topolab_tda.ladder` | npm and Python only |

Functions of the crate with no npm or Python counterpart include RIVET's built-in functions on a point cloud or a metric space (`two_parameter::point_function_points`, `point_function_matrix`), the function-Rips and degree-Rips bifiltrations themselves (`two_parameter::function_rips_points`, `function_rips_matrix`, `degree_rips`), RIVET's grid of bins (`two_parameter::uniform_grid`), the regular triangulations (`triangulation::regular_triangulation_2d`, `regular_triangulation_3d`), zigzag bars with their operation indices (`zigzag::zigzag_bars`), and the reductions by homology and by cohomology apart (`persistence::persistence_diagram`, `persistence::persistence_diagram_cohomology`).

## Next

- The [guides](/guides/alpha-complex/) describe each computation, its options and its limits; the options are the Rust functions' parameters under their npm names.
- The [API reference on docs.rs](https://docs.rs/topolab-tda) documents every public item of the crate.
