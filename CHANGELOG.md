# Changelog

Every user-visible change to `@topolab/tda` is listed here. The format
follows [Keep a Changelog](https://keepachangelog.com/en/1.1.0/); versions
follow [Semantic Versioning](https://semver.org/).

## [Unreleased]

### Added

- **Vineyards over `Z/p`.** `vineyard`, `cubicalVineyard` and `ripsVineyard`
  now take `coeff` (any prime `p` from 2 to 2^31 − 1, default 2), matching
  `persistence`. The result's `coeff` field reports the prime used (type
  `number`).
- **Vineyard representative cycles.** `vineyard`, `cubicalVineyard` and
  `ripsVineyard` now take `representatives: { times, dims? }` to extract one
  representative cycle per persisting vine at each requested time in
  `[0, frames − 1]` over `Z/coeff`, returned as flat typed arrays in
  `representatives` (`times`, `vines`, `dims`, `births`, `deaths`, `offsets`,
  `cells`, `coefficients` in `(−coeff/2, coeff/2]`; types
  `VineyardRepresentatives` and `VineyardRepresentativesOptions`).

### Changed

- **Vineyards are Stable.** `vineyard`, `cubicalVineyard` and `ripsVineyard`
  are now marked Stable, checked against GUDHI 3.12 (`SimplexTree`,
  `CubicalComplex` and `RipsComplex`) on 30 seeded inputs over `Z/2` and
  `Z/3` at every frame and at interpolated times between frames
  (`test/vineyard_gudhi.test.mjs`, live via `scripts/check_python_oracles.py`).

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
  through a straight-line homotopy of values on a single complex over Z/2,
  using the transposition update of Cohen-Steiner, Edelsbrunner, and Morozov
  (SoCG 2006), and returns vines as typed arrays of knots. `cubicalVineyard`
  follows the cubical diagrams of a sequence of images or volumes of the
  same shape, and `ripsVineyard` follows the Rips diagrams of a moving point
  cloud, each building one shared complex and assigning its values at every
  frame. Experimental.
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
