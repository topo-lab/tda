---
title: Migrating from 0.2
description: Every 0.2 call, option and type with its 0.3 replacement, and the results that differ.
---

0.2 was never published; it was the API of builds made from source, under the package name `tda-wasm`. 0.3 replaces it entirely: no 0.2 name is kept, with no aliases and no deprecated names. This page maps every 0.2 call, type and option to its replacement in 0.3.0, then lists the results that differ for the same input.

## What changes everywhere

| 0.2 | 0.3 |
|---|---|
| package `tda-wasm` | `@topolab/tda-wasm` |
| `new GudhiPersistentCohomology()`, `await g.initialize(options)`, then methods | `import * as tda from '@topolab/tda-wasm'; await tda.load(source?)`, then plain functions |
| flat coordinates and a `dimension` argument; `Point3D[]`; `[x, y, z, w]` | a point cloud `{ coords: Float64Array, d }`; `pointCloud(rows)` converts nested arrays; alpha weights are the `weights` option |
| pairs `Float64Array [dimension, birth, death] * m` | a diagram `{ pairs, scale, coeff }`, `pairs[k] = [birth, death, …]` for H_k, one array per dimension (empty ones included) |
| `{ vertices, offsets, filtrations }` | the same arrays plus `scale`, the quantity the values measure ([Filtrations and scales](/concepts/filtrations-and-scales/#scales-and-cutoffs)) |
| `coeffField`, `modulus`, `prime`, `p` | `coeff`, any prime up to 2^31 − 1 (was 46337) |
| no option to drop short pairs (pairs of length zero left out) | the same by default; `minPersistence` on every function that returns a diagram, and on `volumeOptimalCycles`, also leaves out the finite pairs with `death − birth <= minPersistence` |
| `dimension` (coordinates per point) | `points.d` |
| `maxSimplexDimension` | `maxSimplexDim` |
| `threshold` (Rips), `maxFiltration` (ellipsoid), `maxEps` (wing), `maxAlphaSquare` (witness) | `maxEdgeLength`, `maxEdgeLength` or `maxRadius`, `maxEpsilon`, `maxSquaredRelaxation` |
| `dimensions` or `width, height(, depth)` of an image, fastest axis first | `{ values: Float64Array, shape }` in NumPy's order: `shape` is `[height, width]` (`[depth, height, width]`), so reverse a `dimensions` list |
| `ValidationError` (an `Error` named so), `Error` with a prefix such as `"Rips complex computation failed: "` | `TypeError` (wrong type) or `RangeError` (out of range) naming the parameter; `RangeError` with the engine's message for input an engine refuses; `RangeError` with `code: 'TOO_LARGE'` for input too large for the module's memory; `Error` with the engine's message for a failure inside an engine ([Limits, errors and memory](/concepts/limits-errors-memory/)) |
| alpha and Delaunay–Čech complexes in a simplex tree's order; the others by value, dimension, then colex (largest vertices compared first) | every complex in one order: value, then dimension, then lexicographic on the increasing vertex lists (smallest vertices compared first) |
| each simplex's vertices decreasing (`[2, 1, 0]`) in every complex, and in messages | increasing (`[0, 1, 2]`), as GUDHI's Python interface and Dionysus list them; inputs may list them in any order (sorted), a vertex listed twice is a `RangeError`; `flatten` sorts each list |
| `withSimplices: true` and `{ pairs, complex, extras }` | `complex: true` and the diagram with a `complex` field (the builder's result, extras included) |
| `dist/persistent_cohomology.{mjs,wasm}`, `tda-wasm/dist/*` | `@topolab/tda-wasm/tda.wasm` and `@topolab/tda-wasm/ladder.wasm`; every other built file is private |
| `tda-wasm/persistent_cohomology`, `tda-wasm/persistent_cohomology_types`, `tda-wasm/types` | `@topolab/tda-wasm` |

The order of the simplices and of the vertices within a simplex changed; every set of simplices and every value did not (apart from the results listed [below](#results-that-differ)). Diagrams are unchanged as multisets; the order of the pairs within a dimension follows the new order where values tie.

## Loading

| 0.2 | 0.3 |
|---|---|
| `new GudhiPersistentCohomology()` + `await g.initialize(options)` | `await load(source?)` |
| `await getDefaultInstance(options)` | `await load(source?)` |
| `initialize({ wasmBinary })`, `initialize({ locateFile })` | `load(bytes)`, `load(url)` (also a `Response` or a `WebAssembly.Module`) |
| `g.isInitialized()` | `isLoaded()` |
| `g.dispose()` | `unload()` |
| (none) | `version()` |
| `GudhiAlphaComplex` | removed: `load()` and the functions |

0.2 set `require`, `__filename` and `__dirname` on `globalThis` in Node; `load()` writes nothing to `globalThis`. See [Getting started](/getting-started/#loading-the-module).

## Complexes

| 0.2 | 0.3 |
|---|---|
| `computeRipsComplex(points, dimension, maxEdgeLength, maxSimplexDimension)` | `ripsComplex({ coords, d }, { maxEdgeLength, maxSimplexDim })` |
| `computeRipsComplexFromDistanceMatrix(matrix, numPoints, maxEdgeLength, maxSimplexDimension)` | `ripsComplex({ distances }, { maxEdgeLength, maxSimplexDim })` |
| `computeCechComplex(points, dimension, maxRadius, maxSimplexDimension)` | `cechComplex(points, { maxRadius, maxSimplexDim })` |
| `computeDelaunayCechComplex(points, dimension, maxRadius, maxSimplexDimension)` | `delaunayCechComplex(points, { maxRadius, maxSimplexDim })` |
| `computeWeightedAlphaComplex(points, maxSquaredRadius)` | `alphaComplex({ coords, d: 3 }, { weights, maxSquaredRadius })` |
| `computeCoupledAlphaComplex2D(points, colors, maxSquaredRadius, maxSimplexDimension)` | `coupledAlphaComplex({ coords, d: 2 }, { colors, maxSquaredRadius, maxSimplexDim })` |
| `computeEuclideanWitnessComplex(points, dimension, numLandmarks, maxAlphaSquare, maxSimplexDimension)` | `witnessComplex(points, { landmarks, maxSquaredRelaxation, maxSimplexDim })` |
| `computeKFoldCoverComplex(points, k, maxSquaredRadius, maxSimplexDimension)` | `kFoldCoverComplex({ coords, d: 3 }, { k, maxSquaredRadius, maxSimplexDim })` |
| `computeEllipsoidRipsComplex(points, dimension, neighborhoodSize, axesMode, maxSimplexDimension, maxFiltration)` | `ellipsoidRipsComplex(points, { neighbors, axes, maxEdgeLength, maxSimplexDim })` |
| `computeEllipsoidCechComplex(points, dimension, neighborhoodSize, axesMode, maxSimplexDimension, maxFiltration)` | `ellipsoidCechComplex(points, { neighbors, axes, maxRadius, maxSimplexDim })`: values are the radius, half the 0.2 values; pass `maxRadius: maxFiltration / 2` |
| `computeEllipsoidGeometry(points, dimension, neighborhoodSize, axesMode)` | `ellipsoids(points, { neighbors, axes })` |
| `computeWingComplex(points2d, q, theta, normalsOrK, maxSimplexDimension, maxEps)` | `wingComplex({ coords, d: 2 }, { q, theta, normals, maxEpsilon, maxSimplexDim })` |
| `computeWingGeometry(points2d, q, theta, normalsOrK)` | `wings(points, { q, theta, normals })` |
| `computeBoxFiltration(points, dimension, stepSize, alpha, maxSteps, maxSimplexDimension, includeBoxes)` | `boxFiltration(points, { stepSize, growth, maxSteps, maxSimplexDim, boxes })`; the result's `alpha` is `growth` |
| `computeCubicalComplex(dimensions, data)` | `cubicalComplex({ values, shape: [...dimensions].reverse() })`; the result's `dimensions` (of each cell) is `dims`, its `shape` in NumPy's order |
| `computeCubicalComplex2D(imageData, width, height)` | `cubicalComplex({ values, shape: [height, width] })` |
| `computeCubicalComplex3D(volumeData, width, height, depth)` | `cubicalComplex({ values, shape: [depth, height, width] })` |
| `build…Handle(…)`, `ComplexHandle`, `handle.persistence()`, `handle.simplices()`, `handle.dispose()`, `complexHandleCount()` | removed: `xComplex(…)` returns plain arrays; `persistence(complex)`; `xPersistence(…, { complex: true })`. For repeated reductions of one complex, the experimental [`prepareComplex`](/guides/prepared-complexes/) |
| a full Čech or witness complex of more than 2^25 simplices: built in full, then the module ran out of memory or refused it | refused while it is built, with an `Error`: `input too large: the Čech complex would have more than 33554432 simplices (33554433 or more); lower the threshold or the simplex dimension` (`the witness complex` for `witnessComplex`) |

## Persistence

| 0.2 | 0.3 |
|---|---|
| `computePersistence(complex, coeffField)` | `persistence(complex, { coeff })` |
| `computeRipsPersistence(points, dimension, maxDim, threshold, modulus)` | `ripsPersistence({ coords, d }, { maxDim, maxEdgeLength, coeff })` (`maxDim` defaults to 1) |
| `computeRipsPersistenceFromDistanceMatrix(matrix, numPoints, maxDim, threshold, modulus)` | `ripsPersistence({ distances }, { maxDim, maxEdgeLength, coeff })` |
| `computeRipsPersistenceWithRepresentatives(points, dimension, maxDim, threshold, modulus, { kind, dimensions })` | `ripsPersistence(points, { maxDim, maxEdgeLength, coeff, representatives: { kind, dims } })`; the result's `representatives` |
| `computeRipsPersistenceWithRepresentativesFromDistanceMatrix(…)` | `ripsPersistence({ distances }, { …, representatives })` |
| `computeRipsPipeline(points, dimension, maxEdgeLength, maxSimplexDimension, coeffField, options)` | `ripsPersistence(points, { maxDim: maxSimplexDimension - 1, maxEdgeLength, coeff })`, and `ripsComplex` for the complex |
| `computeCechPipeline(points, dimension, maxRadius, maxSimplexDimension, coeffField, options)` | `cechPersistence(points, { maxRadius, maxSimplexDim, coeff, complex })` |
| `computeDelaunayCechPipeline(…)` | `cechPersistence(…)` (the same diagram; for points in dimension 1 to 3 it is computed on the Delaunay–Čech complex) |
| `computeWeightedAlphaPipeline(points, maxSquaredRadius, coeffField, options)` | `alphaPersistence(points, { weights, maxSquaredRadius, coeff, complex })` |
| `computeKFoldCoverPipeline(points, k, maxSquaredRadius, maxSimplexDimension, coeffField, options)` | `kFoldCoverPersistence(points, { k, maxSquaredRadius, maxSimplexDim, coeff, complex })`; the mosaic and the diagnostics come with `complex` |
| `computeEllipsoidRipsPipeline(…, coeffField, options)` | `ellipsoidRipsPersistence(points, { neighbors, axes, maxEdgeLength, maxSimplexDim, coeff, complex })` |
| `computeEllipsoidCechPipeline(…, coeffField, options)` | `ellipsoidCechPersistence(points, { neighbors, axes, maxRadius, maxSimplexDim, coeff, complex })` (radius scale) |
| `computeWingPipeline(…, coeffField, options)` | `wingPersistence(points, { q, theta, normals, maxEpsilon, maxSimplexDim, coeff, complex })` |
| `computeBoxFiltrationPipeline(…, coeffField, options)` | `boxFiltrationPersistence(points, { stepSize, growth, maxSteps, maxSimplexDim, boxes, coeff, complex })` |
| `computeCubicalPersistence(dimensions, data, coeffField)` | `cubicalPersistence({ values, shape: [...dimensions].reverse() }, { coeff })` |
| `computeCubicalPersistence2D(imageData, width, height)` | `cubicalPersistence({ values, shape: [height, width] })` |
| `computeCubicalPersistenceFromVertices2D(vertexData, width, height)` | `cubicalPersistence({ values, shape: [height, width] }, { construction: 'V' })` |
| `computeZigzagPersistence(operations)` → `{ bars: { dimension, birth_index, death_index }[] }` | `zigzagPersistence(ops).indexPairs[k]`, `[birth, death, …]`, `Infinity` (was -1) for a bar alive after the last operation |
| `computeFilteredZigzagPersistence(operations)` → `{ bars: { dimension, birth_value, death_value }[] }` | `zigzagPersistence(ops).pairs[k]`, present when every operation has a value |
| `createInsertOp(cellId, boundary, dimension, filtration)` | `insertOp(cell, boundary, dim, value?)` → `{ type: 'insert', cell, boundary, dim, value }` |
| `createRemoveOp(cellId, filtration)` | `removeOp(cell, value?)` → `{ type: 'remove', cell, value }` |
| `computeVolumeOptimalCycle(complex, ambientDim, birth, death)` | `volumeOptimalCycles(complex, { dim: ambientDim - 1, pair: [birth, death] })` |
| `computeVolumeOptimalCyclesMergeTree(complex, ambientDim)` | `volumeOptimalCycles(complex, { dim: ambientDim - 1 })`; the result's `dimension` is `dim`, `method` is removed |

## Reading diagrams

| 0.2 | 0.3 |
|---|---|
| `computeBettiNumbers(complex, value, coeffField)` | `bettiNumbers(persistence(complex, { coeff }), value)`: read off the diagram, one entry per dimension of the diagram |
| `computeBettiCurve(complex, values, coeffField)` | `bettiCurve(persistence(complex, { coeff }), values)` |
| `computePersistenceLandscape(pairs, level, evaluationPoints)` | `persistenceLandscape(D.pairs[k], { grid, layers })[level - 1]`: one dimension's pairs, every layer up to `layers` |
| `computePersistenceImage(pairs, resolution, bounds, sigma, weightPower)` → `{ image, width, height, bounds }` | `persistenceImage(D.pairs[k], { resolution, bounds, sigma, weightPower })` → `{ values, shape: [rows, columns], bounds }`; a two-element `resolution` is `[rows, columns]` (was `[width, height]`), `bounds` defaults to `'auto'` |
| `computeBottleneckDistance(pairs1, pairs2)` (every dimension matched together) | `diagramBottleneck(D.pairs[k], E.pairs[k]).distance`, one dimension at a time |
| `computeBottleneckDistanceForDimension(pairs1, pairs2, k)` | `diagramBottleneck(D.pairs[k], E.pairs[k]).distance` |
| `computeWassersteinDistance(pairs1, pairs2, q = 2)` (every dimension matched together) | `diagramWasserstein(D.pairs[k], E.pairs[k], { order: q }).distance`, one dimension at a time; `order` has no default |
| `computeWassersteinDistanceForDimension(pairs1, pairs2, k, q = 2)` | `diagramWasserstein(D.pairs[k], E.pairs[k], { order: q }).distance` (`internalP` defaults to `Infinity`, the 0.2 metric) |
| `computeWassersteinDistanceGreedy`, `computeWassersteinDistanceForDimensionGreedy` | removed (the cost of a greedy matching, not the Wasserstein distance): `diagramWasserstein` |

Both distances now return the matching as well: `{ distance, matching }`. See [Diagram distances](/guides/diagram-distances/).

## Helpers

| 0.2 | 0.3 |
|---|---|
| `materialize(complex)` | `materialize(complex)` |
| `materialize(pairs)` → `PersistencePair[]` | removed: `D.pairs[k]` lists the pairs of H_k |
| `materialize(cycles)` → `VolumeOptimalCycleResult[]` | `materialize(cycles)` → `VolumeOptimalCycle[]` (`dim`, no `method`) |
| `materialize(representatives)` → `RipsRepresentative[]` | `materialize(result.representatives)` (`dim` for `dimension`; `pairIndex` within the pairs of that dimension) |
| `flatten(simplices)` | `flatten(simplices, scale?)` (the complex carries `scale`, `'value'` by default) |
| `simplexVertices(complex, i)` | `Array.from(c.vertices.subarray(c.offsets[i], c.offsets[i + 1]))` |
| `flatComplexStats(complex)` | removed: the counts come from `offsets` |
| `lifetime`, `isEssential`, `filterPairsByLifetime`, `groupPairsByDimension`, `getEssentialFeatures`, `createPersistenceDiagram` | removed: a diagram is already grouped by dimension; each of the others is a line on `D.pairs[k]` |
| `pointsToCoordinates`, `coordinatesToPoints`, `validateCoordinates` | `pointCloud(rows)`; the functions check their input |
| `validateCubicalInput`, `validateZigzagOperations`, `operationsToFlat`, `ZigzagOpType` | removed: the functions check their input |
| `handleFinalizerStats` | removed |
| `computeMapper` | removed, with no replacement in this package |

## Types

| 0.2 | 0.3 |
|---|---|
| `Point3D`, `WeightedPoint3D` | `PointCloud` and the `weights` option |
| `FlatSimplices`, `ComplexResult` | `Complex` |
| `ComplexLike` | `ComplexLike` (with an optional `scale`) |
| `CubicalCells` | `CubicalComplex` |
| `KFoldCoverResult`, `KFoldExtras` | `KFoldCoverComplex` |
| `BoxFiltrationResult`, `BoxExtras` | `BoxFiltration` |
| `EllipsoidAxesMode` | `EllipsoidAxes` |
| `PersistencePair`, `PersistenceDiagram`, `Diagram` (pairs in either form) | `Diagram` (`{ pairs, scale, coeff }`) |
| `PipelineOptions`, `PipelineResult` | `BuilderPersistenceOptions`, `BuilderPersistence` (`persistence()` takes `PersistenceOptions`) |
| `RipsRepresentativesOptions`, `RipsRepresentativeKind` | `RepresentativesOptions` (`kind`, `dims`) |
| `RipsRepresentatives` (with `pairs`) | `RipsRepresentatives` (with `dims`, `pairIndex`, `births`, `deaths`) in `RipsPersistence` |
| `VolumeOptimalCycleResult` | `VolumeOptimalCycle` |
| `ZigzagOperation`, `ZigzagBar`, `FilteredZigzagBar`, `ZigzagPersistenceResult`, `FilteredZigzagPersistenceResult` | `ZigzagOp` (`InsertOp`, `RemoveOp`), `ZigzagPersistence` |
| `ModuleOptions` | `LoadSource` |
| `ValidationError` | `TypeError`, `RangeError` |
| `GudhiPersistentCohomologyModule`, `GudhiAlphaModule`, `RawRipsRepresentatives`, `HandleModule` | removed (the module is private) |

## `@topolab/tda-wasm/ladder`

| 0.2 | 0.3 |
|---|---|
| `tda-wasm/ladder` | `@topolab/tda-wasm/ladder` |
| `await initLadder(source)` | `await load(source?)`; also `unload()`, `isLoaded()` |
| `ladderVersion()` | `version()` (the package version) |
| `ladderIntervalName(iv)` | `intervalName(iv)` |
| `{ dimension, prime }` (`LadderOptions`) | `{ dim, coeff }` |
| `ripsThinningLadder(points: number[][], { keep, thresholds, maxDim })` | `ripsThinningLadder({ coords, d }, { keep, edgeLengths, maxSimplexDim })` |
| `IntervalApproximation.dimension`, `.prime`; `CL4Decomposition.dimension`, `.prime` | `.dim`, `.coeff` |
| `TypeError` for every refusal | `TypeError` (wrong type), `RangeError` (out of range, or the engine's "invalid input"), `Error` (an engine failure) |
| `generator: "tda-wasm/ladder 0.1.0 …"` in a CPD record | `"@topolab/tda-wasm/ladder 0.3.0 …"` |

`ripsThinningLadder`, `intervalApproximation`, `connectedPersistenceDiagram`, `decomposeCL4`, `courseRank`, `cl4Catalogue`, `clnCatalogue` and `flattenLadderFiltration` keep their names. See [Commutative ladders](/guides/commutative-ladders/).

## The module

The 0.2 module was compiled by Emscripten from C++. The 0.3 module is Rust only, built with wasm-bindgen. Two things differ for a host:

| What | 0.2 | 0.3 |
|---|---|---|
| WebAssembly features the module needs | SIMD and exception handling | SIMD, bulk memory and reference types; no exception handling |
| Declared maximum memory | 2 GiB | 4 GiB; a host may refuse growth earlier ([Memory](/concepts/limits-errors-memory/#memory)) |

Catch `error.code === 'TOO_LARGE'` rather than matching message text or treating every `RangeError` as an out-of-memory error. After an engine trap the instance is replaced: do not call `load()` again.

## Results that differ

Same calls, different results, where the earlier result was wrong or not a function of the input. These changed during the development of 0.3, after the API above was fixed; the left column is the behaviour of the builds before each change.

| Input | Earlier builds | 0.3.0 |
|---|---|---|
| `alphaComplex`, `alphaPersistence`, `delaunayCechComplex`, `cechPersistence` on lattices, cospherical or cocircular points | ties broken by the rounding of the coordinates centred on a rounded centroid and of the lifted heights: a triangulation regular for slightly different sites | the regular triangulation of the input in exact arithmetic, ties broken by a consistent perturbation; on the alpha path CGAL's rule, so the complex is GUDHI's exact alpha complex simplex for simplex. Values and pairs change where the old triangulation was not the input's |
| the same functions on nearly flat points that are not exactly flat (planes and lines with decimal coefficients, sheets thinner than about 1e-11 of the extent) | flattened by the affine rank's tolerance and built in 2D or 1D on rounded projections | built at the exact rank (3D or 2D), as GUDHI's exact alpha complex: alpha adds simplices at very large values, Delaunay–Čech at their enclosing radii, and the call is far slower (87 times the instructions on 20,000 points of a decimal plane). `flatTolerance: 1e-11` makes the same flattening decisions as before, not the same values ([Alpha complex](/guides/alpha-complex/)) |
| `alphaComplex`, `alphaPersistence`, `kFoldCoverComplex`, `kFoldCoverPersistence`: every value | the radii of an elimination on the Gram system: off by up to 1.1e-6 relatively on 10,000 uniform points and 3.0e-5 on 100,000, more on near-flat input; k-fold radii up to 2.9e-10 | within 2^-44 relatively of the exact value ([Numerical contracts](/concepts/numerical-contracts/#alpha-and-k-fold-filtration-values)): last bits change everywhere, orders at a cutoff and diagrams on near-flat input and on lattices |
| `cechComplex` (points in dimension 1 to 4), `cechPersistence`, `delaunayCechComplex`: every value | containment with a relative slack of 1e-10 and an elimination that dropped points at a relative pivot of 1e-12 (acute needle triangles 8,192 ulps off, a tetrahedron at 1e12 off by 1.5e-8) | within 2^-44 of the exact smallest enclosing ball's radius: last bits change on general input, orders and diagrams on lattices and near-cospherical points |
| `cechComplex`, `cechPersistence`, `delaunayCechComplex` with differences beyond about 2^±511 | radii of 0 or `+Infinity`; NaN radii dropped simplices or made `delaunayCechComplex` refuse | the nearest double of each radius; no value is NaN |
| `alphaComplex`, `alphaPersistence` with weights or coordinates whose squared radii leave the double range | a `RangeError` "weighted alpha complex: N filtration value(s) are NaN ..." | the complex, its values the nearest doubles of the exact ones: `+Infinity` or `-Infinity` beyond the range. Code that caught the `RangeError` to detect such input can test for infinite values instead |
| `alphaComplex`, `alphaPersistence` on exactly coplanar input with three or more collinear points on the border of the hull | zero-area triangles and their long edges | left out: they are not in the alpha complex (GUDHI's exact alpha complex does not list them either) |
| `alphaComplex`, `alphaPersistence` with two or more points at one position and different weights | the copy inserted first was the vertex, whatever its weight | the heaviest copy is the vertex and the others are hidden, as in CGAL and GUDHI; equal weights keep the smallest index (GUDHI keeps the last) |
| `alphaComplex`, `alphaPersistence` on coplanar input, `delaunayCechComplex`, `cechPersistence` on 2D or coplanar input, with four or more cocircular points | one of the valid triangulations, which on the alpha path changed between calls | the triangulation a consistent rule picks, the same on every call |
| `kFoldCoverComplex`, `kFoldCoverPersistence`: large finite radii | squared radii above four times the bounding-box diagonal squared became `Infinity` | finite radii within 2^-44 |
| `kFoldCoverComplex`, `kFoldCoverPersistence` at k ≥ 2 on exactly degenerate input (five or more cospherical points, four coplanar ones) | on some of it, a complex that is not the order-k mosaic | the exact enumeration decides: the order-k mosaic, or the refusal for exactly cospherical points |
| `wings`, `wingComplex`, `wingPersistence` with `normals: k` | the k nearest neighbours among tied distances, and the order of the fit's sums, were left to the C++ library | the k smallest (squared distance, index) pairs, ascending: lower indices win ties. Normals on clouds with tied neighbour distances can differ, flips included |
| `boxFiltration`, `boxFiltrationPersistence` with a step count past 2^31 − 1 | `numSteps: -2147483648` and no edges, `maxSteps` ignored | `maxSteps` caps the step count first; an uncapped one past 2^31 − 1 is a `RangeError` ("step size too small") |
