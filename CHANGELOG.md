# Changelog

Every user-visible change to `@topolab/tda` is listed here. The format
follows [Keep a Changelog](https://keepachangelog.com/en/1.1.0/); versions
follow [Semantic Versioning](https://semver.org/), under which a 0.x version
promises no compatibility.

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
- **Vineyards.** `vineyard(complex, frames)`: the classes of a diagram
  followed through a straight-line homotopy of the values on one complex, by
  the transposition update of Cohen-Steiner, Edelsbrunner and Morozov (SoCG
  2006), over Z/2; the vines as typed arrays of knots. `cubicalVineyard`
  follows the cubical diagrams of a sequence of images or volumes of one
  shape, and `ripsVineyard` the Rips diagrams of a moving point cloud, on
  one complex they build and value at every frame. Experimental.
- **Diagrams.** `bettiNumbers`, `bettiCurve`, `persistenceLandscape`,
  `persistenceImage`, and the exact `diagramBottleneck` and
  `diagramWasserstein`.
- **Data.** Point clouds `{ coords, d }` (`pointCloud` converts nested
  arrays), images `{ values, shape }` in NumPy's axis order, complexes as
  typed arrays (`flatten`, `materialize`). Every result is plain data with no
  memory inside WebAssembly, except the handle of the experimental
  `prepareComplex`.
- **Errors.** `TypeError` or `RangeError` naming the parameter for a bad
  argument, `RangeError` with the engine's message for an input an engine
  refuses, `Error` for a failure inside an engine or a call before `load()`.
  An input too large for the module's memory is a `RangeError` with
  `code: 'TOO_LARGE'` and a `details` object (types `CapacityError`,
  `CapacityDetails`); the instance is replaced before the error is thrown, so
  the next call needs no `load()`.
- **Runtimes.** ES modules only, no runtime dependencies. Node.js 22 or later,
  or a browser with WebAssembly SIMD, bulk memory and reference types.
- **Licence.** MIT (LICENSE); third-party notices in THIRD_PARTY_LICENSES.md.

### Changed

- **Name.** The library is topolab TDA and its npm package is `@topolab/tda`.
  Import specifiers, error messages and the `generator` field of a
  connected persistence diagram name `@topolab/tda`.
