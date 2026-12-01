# Changelog

Every user-visible change to `@topolab/tda`, the npm package, is listed here,
and to the Python package `topolab-tda` and the Rust crate `topolab-tda`, each
under its own name. The format follows
[Keep a Changelog](https://keepachangelog.com/en/1.1.0/); each package's
versions follow [Semantic Versioning](https://semver.org/).

## [0.1.0] — Python package `topolab-tda`, first release

### Added

- **The Python package** `topolab-tda`, imported as `topolab_tda`: every
  function of `@topolab/tda` 0.4.0 but `load`, `unload` and `isLoaded`, under
  its snake_case name, with the same options as keyword-only arguments and
  the same defaults; `topolab_tda.ladder` and `topolab_tda.experimental` as
  the entry points `@topolab/tda/ladder` and `@topolab/tda/experimental`.
  NumPy arrays in and out (a diagram's `pairs[k]` is an `(n, 2)` array), the
  results as frozen dataclasses, the refusals as `TypeError`, `ValueError`,
  `MemoryError` and `RuntimeError` with the npm package's messages. It calls
  the same Rust engine through PyO3, and every engine call releases the GIL.
  Wheels (abi3) for CPython 3.10 and later on macOS arm64 and x86-64, Linux
  x86-64 and aarch64 (manylinux_2_28) and Windows x86-64; the source
  distribution builds with Rust 1.85 or later. NumPy 1.23 or later is its
  only dependency.

## [0.1.0] — Rust crate `topolab-tda`, first release

### Added

- **The Rust crate** `topolab-tda`, the engine the npm and Python packages
  call, compiled natively: Vietoris–Rips persistence with representatives,
  cubical persistence of images and volumes, the alpha, Delaunay–Čech, Čech,
  witness, k-fold cover, ellipsoid, wing and box complexes, persistence of
  any filtered complex over Z/p, zigzag persistence, vineyards,
  volume-optimal cycles, Betti curves, persistence landscapes and images, and
  two-parameter persistence over Z/2 with RIVET's input files. Pure Rust
  (`#![forbid(unsafe_code)]`), Rust 1.85 or later; invalid input returns
  `Err(topolab_tda::Error)`. The diagram distances are in the crate
  `topolab-ot`.

## [0.4.0]

### Added

- **Two-parameter persistence** (experimental, over Z/2).
  `functionRipsPresentation`, `degreeRipsPresentation` and
  `bifiltrationPresentation` compute a minimal presentation of the homology
  of a function-Rips or degree-Rips bifiltration or of any bifiltered
  complex, one grade a cell or several; `bigradedBetti` gives the bigraded Betti numbers and
  the Hilbert function, and `fiberedBarcode` the barcode along one or
  several lines. The live example of the Two-parameter persistence guide
  shows them.
  `coarsenPresentation` coarsens a presentation onto RIVET's grid of bins,
  and `augmentedArrangement` (`@topolab/tda/experimental`, a handle that owns
  native memory) builds RIVET's augmented arrangement, whose
  `fiberedBarcode` answers from a stored barcode template per cell; its
  barcodes agree with RIVET's in `benchmarks/two_parameter/rivet_fibered.py`.
  `parseRivetInput` reads RIVET's input data files, `rivetPresentation`
  computes the module such a file describes, and `firepPresentation` the
  module of a chain complex of free bigraded modules (RIVET's FIRep).
  `rivetPresentation` computes RIVET's built-in functions
  (`--function balldensity[r]`, `gaussian[σ]`, `eccentricity[p]`, with
  RIVET's defaults for empty brackets) from the points or the metric space.
  `rivetPresentation(text, { degree })` takes the text of a file, not
  `parseRivetInput`'s result, and its degree defaults to 0, as RIVET's
  `--homology`; both functions call the Rust crate's reader and need the
  module. The Rust crate `topolab-tda` offers the same module
  (`two_parameter`), RIVET files included (`parse_rivet_input`,
  `rivet_presentation`); a line given to `fiberedBarcode` by its angle or
  its direction is built by the crate's `Line::from_angle` or `Line::new`,
  so the npm package, the Python package and the crate return the same
  bits.

## [0.3.1]

### Fixed

- The changelog. 0.3.0 shipped the vineyard additions (any prime field, representative
  cycles at chosen times) under an `[Unreleased]` heading; they are listed under 0.3.0 below. The
  code is the same as in 0.3.0.

## [0.3.0] — first public release

### Added

- **Entry points.** `@topolab/tda` (the root), `@topolab/tda/ladder`
  (commutative ladders, a WebAssembly module of its own, experimental as a
  whole) and `@topolab/tda/experimental` (`prepareComplex`), plus the
  binaries `@topolab/tda/tda.wasm` and `@topolab/tda/ladder.wasm`
  for `load(source)`, and `@topolab/tda/package.json`.
- **Loading.** `load`, `unload`, `isLoaded` and `version` on the root and on
  `./ladder`; the functions that need the module throw until `load()` resolves.
- **Complexes.** Rips, Čech, Delaunay–Čech, alpha (weighted or unweighted),
  coupled alpha (2D), weak witness, k-fold cover, ellipsoid (Rips-type and
  Čech), wing, box and cubical complexes. `cechPersistence`,
  `alphaPersistence`, `kFoldCoverPersistence`, `ellipsoidRipsPersistence`,
  `ellipsoidCechPersistence`, `wingPersistence` and
  `boxFiltrationPersistence` build the complex and reduce it in one call.
- **Persistence.** `persistence` of any explicit complex, `ripsPersistence`
  (with cycle or cocycle representatives), `cubicalPersistence`,
  `zigzagPersistence` with `insertOp` and `removeOp`, and
  `volumeOptimalCycles`. The `coeff` option takes any prime `p` up to
  2^31 − 1 (`Z/p`); zigzag persistence is over Z/2.
- **Vineyards.** `vineyard(complex, frames)` follows persistence classes
  through a straight-line homotopy of values on a single complex, using the
  transposition update of Cohen-Steiner, Edelsbrunner, and Morozov
  (SoCG 2006), and returns vines as typed arrays of knots. `cubicalVineyard`
  follows the cubical diagrams of a sequence of images or volumes of the
  same shape, and `ripsVineyard` follows the Rips diagrams of a moving point
  cloud, each building one shared complex and assigning its values at every
  frame. All three take `coeff` (any prime `p` from 2 to 2^31 − 1, default
  2, reported in the result's `coeff`) and `representatives: { times, dims? }`,
  which returns one representative cycle over `Z/coeff` per persisting vine
  at each requested time in `[0, frames − 1]` (`VineyardRepresentatives`,
  `VineyardRepresentativesOptions`). Stable: checked against GUDHI 3.12
  (`SimplexTree`, `CubicalComplex` and `RipsComplex`) on 30 seeded inputs
  over `Z/2` and `Z/3` at every frame and at interpolated times between
  frames.
- **Diagrams.** `bettiNumbers`, `bettiCurve`, `persistenceLandscape`,
  `persistenceImage`, and the exact `diagramBottleneck` and
  `diagramWasserstein`.
- **Data.** Point clouds `{ coords, d }` (`pointCloud` converts nested
  arrays), images `{ values, shape }` in NumPy's axis order, complexes as
  typed arrays (`flatten`, `materialize`). Every result is plain data with no
  memory inside WebAssembly, except the handle of the experimental
  `prepareComplex`.
- **Errors.** `TypeError` or `RangeError` naming the parameter for a bad
  argument, and a `TypeError` naming the function and the key for an option
  the function does not take; `RangeError` with the engine's message for an
  input an engine refuses, and with a message that starts with
  `input too large:` for an input over a fixed size limit; `Error` for a
  failure inside an engine or a call before `load()`. Every entry of an array
  of numbers must be a number; typed arrays made in another realm are
  accepted. An input too large for the module's memory is a `RangeError` with
  `code: 'TOO_LARGE'` and a `details` object (types `CapacityError`,
  `CapacityDetails`); the instance is replaced before the error is thrown, so
  the next call needs no `load()`.
- **Runtimes.** ES modules only, no runtime dependencies. Node.js 22 or later,
  or a browser with WebAssembly SIMD, bulk memory and reference types.
- **Licence.** MIT (LICENSE); third-party notices in THIRD_PARTY_LICENSES.md.
