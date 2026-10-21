# Migrating to `@topolab/tda-wasm` 0.3

0.3.0 is the API of the 2026-10 review (rows s1–s5, g1–g14, u1–u4,
t01–t26, l1–l4, m1–m2 and p1–p5, approved 2026-10-10). Nothing of the 0.2
API is kept: no aliases, no deprecated names. This table maps every 0.2
call, type and option to its replacement.

## What changes everywhere

| 0.2 | 0.3 |
|---|---|
| package `tda-wasm` | `@topolab/tda-wasm` (`"private": true` until the first publish) |
| `new GudhiPersistentCohomology()`, `await g.initialize(options)`, then methods | `import * as tda from '@topolab/tda-wasm'; await tda.load(source?)`, then plain functions |
| flat coordinates and a `dimension` argument; `Point3D[]`; `[x, y, z, w]` | a point cloud `{ coords: Float64Array, d }`; `pointCloud(rows)` converts nested arrays; alpha weights are the `weights` option |
| pairs `Float64Array [dimension, birth, death] * m` | a diagram `{ pairs, scale, coeff }`, `pairs[k] = [birth, death, …]` for `H_k`, one array per dimension (empty ones included) |
| `{ vertices, offsets, filtrations }` | the same arrays plus `scale`, the quantity the values measure |
| `coeffField`, `modulus`, `prime`, `p` | `coeff`, any prime up to `2^31 − 1` (was 46337) |
| no option to drop short pairs (pairs of length zero left out) | the same by default; `minPersistence` (GUDHI's `min_persistence`, added after 0.3.0) on every function that returns a diagram, and on `volumeOptimalCycles`, also leaves out the finite pairs with `death − birth <= minPersistence`, with their representatives and cycles; `zigzagPersistence(ops, { minPersistence })` |
| `dimension` (coordinates per point) | `points.d` |
| `maxSimplexDimension` | `maxSimplexDim` |
| `threshold` (Rips), `maxFiltration` (ellipsoid), `maxEps` (wing), `maxAlphaSquare` (witness) | `maxEdgeLength`, `maxEdgeLength` / `maxRadius`, `maxEpsilon`, `maxSquaredRelaxation` |
| `dimensions` / `width, height(, depth)` of an image, fastest axis first | `{ values: Float64Array, shape }`, NumPy's order: `shape` is `[height, width]` (`[depth, height, width]`), so reverse a `dimensions` list |
| `ValidationError` (an `Error` named so), `Error` with a prefix such as `"Rips complex computation failed: "` | `TypeError` (wrong type) or `RangeError` (out of range) naming the parameter; `Error` with the engine's own message for a failure inside an engine |
| alpha and Delaunay–Čech complexes in a simplex tree's order; the others by value, dimension, then colex (largest vertices compared first) | every complex in one order: value, then dimension, then lexicographic on the increasing vertex lists (smallest vertices compared first) |
| each simplex's vertices decreasing (`[2, 1, 0]`) in every complex, and in messages | increasing (`[0, 1, 2]`), as GUDHI's Python interface and Dionysus list them; inputs may list them in any order (sorted), a vertex listed twice is a `RangeError`; `flatten` sorts each list |
| `withSimplices: true` and `{ pairs, complex, extras }` | `complex: true` and the diagram with a `complex` field (the builder's result, extras included) |
| `dist/persistent_cohomology.{mjs,wasm}`, `tda-wasm/dist/*` | `@topolab/tda-wasm/tda.wasm` and `@topolab/tda-wasm/ladder.wasm`; every other built file is private |
| `tda-wasm/persistent_cohomology`, `tda-wasm/persistent_cohomology_types`, `tda-wasm/types` | `@topolab/tda-wasm` |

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
| a full Čech or witness complex of more than 2^25 simplices: built in full, then the module ran out of memory or refused it (`input too large: the complex would have more than 33554432 simplices …`) | refused while it is built, an `Error`: `input too large: the Čech complex would have more than 33554432 simplices (33554433 or more); lower the threshold or the simplex dimension` (`the witness complex` for `witnessComplex`); since 2026-10-15, when both builders moved to the Rust core |
| `computeKFoldCoverComplex(points, k, maxSquaredRadius, maxSimplexDimension)` | `kFoldCoverComplex({ coords, d: 3 }, { k, maxSquaredRadius, maxSimplexDim })` |
| `computeEllipsoidRipsComplex(points, dimension, neighborhoodSize, axesMode, maxSimplexDimension, maxFiltration)` | `ellipsoidRipsComplex(points, { neighbors, axes, maxEdgeLength, maxSimplexDim })` |
| `computeEllipsoidCechComplex(points, dimension, neighborhoodSize, axesMode, maxSimplexDimension, maxFiltration)` | `ellipsoidCechComplex(points, { neighbors, axes, maxRadius, maxSimplexDim })`: values are the radius, half the 0.2 values; pass `maxRadius: maxFiltration / 2` |
| `computeEllipsoidGeometry(points, dimension, neighborhoodSize, axesMode)` | `ellipsoids(points, { neighbors, axes })` |
| `computeWingComplex(points2d, q, theta, normalsOrK, maxSimplexDimension, maxEps)` | `wingComplex({ coords, d: 2 }, { q, theta, normals, maxEpsilon, maxSimplexDim })` |
| `computeWingGeometry(points2d, q, theta, normalsOrK)` | `wings(points, { q, theta, normals })` |
| `computeBoxFiltration(points, dimension, stepSize, alpha, maxSteps, maxSimplexDimension, includeBoxes)` | `boxFiltration(points, { stepSize, growth, maxSteps, maxSimplexDim, boxes })`; the result's `alpha` is `growth` |
| `computeCubicalComplex(dimensions, data)` | `cubicalComplex({ values, shape: [...dimensions].reverse() })`; the result's `dimensions` (of each cell) is `dims`, its `shape` NumPy's order |
| `computeCubicalComplex2D(imageData, width, height)` | `cubicalComplex({ values, shape: [height, width] })` |
| `computeCubicalComplex3D(volumeData, width, height, depth)` | `cubicalComplex({ values, shape: [depth, height, width] })` |
| `build…Handle(…)`, `ComplexHandle`, `handle.persistence()`, `handle.simplices()`, `handle.dispose()`, `complexHandleCount()` | removed: `xComplex(…)` returns plain arrays; `persistence(complex)`; `xPersistence(…, { complex: true })` |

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
| `computeBettiNumbers(complex, value, coeffField)` | `bettiNumbers(persistence(complex, { coeff }), value)` (read off the diagram; one entry per dimension of the diagram; since 2026-10-15 in the Rust core, so after `load()`) |
| `computeBettiCurve(complex, values, coeffField)` | `bettiCurve(persistence(complex, { coeff }), values)` |
| `computePersistenceLandscape(pairs, level, evaluationPoints)` | `persistenceLandscape(D.pairs[k], { grid, layers })[level - 1]`: one dimension's pairs, every layer up to `layers` |
| `computePersistenceImage(pairs, resolution, bounds, sigma, weightPower)` → `{ image, width, height, bounds }` | `persistenceImage(D.pairs[k], { resolution, bounds, sigma, weightPower })` → `{ values, shape: [rows, columns], bounds }`; a two-element `resolution` is `[rows, columns]` (was `[width, height]`), `bounds` defaults to `'auto'` |
| `computeBottleneckDistance(pairs1, pairs2)` (every dimension matched together) | `diagramBottleneck(D.pairs[k], E.pairs[k]).distance`, one dimension at a time |
| `computeBottleneckDistanceForDimension(pairs1, pairs2, k)` | `diagramBottleneck(D.pairs[k], E.pairs[k]).distance` |
| `computeWassersteinDistance(pairs1, pairs2, q = 2)` (every dimension matched together) | `diagramWasserstein(D.pairs[k], E.pairs[k], { order: q }).distance`, one dimension at a time; `order` has no default |
| `computeWassersteinDistanceForDimension(pairs1, pairs2, k, q = 2)` | `diagramWasserstein(D.pairs[k], E.pairs[k], { order: q }).distance` (`internalP` defaults to `Infinity`, the 0.2 metric) |
| `computeWassersteinDistanceGreedy`, `computeWassersteinDistanceForDimensionGreedy` | removed (the cost of a greedy matching, not the Wasserstein distance): `diagramWasserstein` |

## Helpers

| 0.2 | 0.3 |
|---|---|
| `materialize(complex)` | `materialize(complex)` |
| `materialize(pairs)` → `PersistencePair[]` | removed: `D.pairs[k]` lists the pairs of `H_k` |
| `materialize(cycles)` → `VolumeOptimalCycleResult[]` | `materialize(cycles)` → `VolumeOptimalCycle[]` (`dim`, no `method`) |
| `materialize(representatives)` → `RipsRepresentative[]` | `materialize(result.representatives)` (`dim` for `dimension`; `pairIndex` within the pairs of that dimension) |
| `flatten(simplices)` | `flatten(simplices, scale?)` (the complex carries `scale`, `'value'` by default) |
| `simplexVertices(complex, i)` | `Array.from(c.vertices.subarray(c.offsets[i], c.offsets[i + 1]))` |
| `flatComplexStats(complex)` | removed: the counts come from `offsets` |
| `lifetime`, `isEssential`, `filterPairsByLifetime`, `groupPairsByDimension`, `getEssentialFeatures`, `createPersistenceDiagram` | removed: a diagram is already grouped by dimension; each of the others is a line on `D.pairs[k]` |
| `pointsToCoordinates`, `coordinatesToPoints`, `validateCoordinates` | `pointCloud(rows)`; the functions check their input |
| `validateCubicalInput`, `validateZigzagOperations`, `operationsToFlat`, `ZigzagOpType` | removed: the functions check their input |
| `handleFinalizerStats` | removed |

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
| `PipelineOptions`, `PipelineResult` | `BuilderPersistenceOptions`, `BuilderPersistence` (`persistence()` takes `PersistenceOptions`, `{ coeff }`) |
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

`ripsThinningLadder`, `intervalApproximation`, `connectedPersistenceDiagram`,
`decomposeCL4`, `courseRank`, `cl4Catalogue`, `clnCatalogue` and
`flattenLadderFiltration` keep their names.

## Results that changed after 0.3.0

Same calls, different results, where the old result was wrong or not a
function of the input. Each change is in CHANGELOG.md with its evidence.

| Input | Before | Now |
|---|---|---|
| `alphaComplex`, `alphaPersistence`, `delaunayCechComplex`, `cechPersistence` on lattices, cospherical or cocircular points (2026-10-17) | ties broken by the rounding of the coordinates centred on a rounded centroid and of the lifted heights (on the alpha path also by the input index): a triangulation regular for slightly different sites, on near-cospherical input not the Delaunay triangulation of the input (the alpha sweep needed the monotonicity repair on 179 of the 1,700 recorded inputs) | the regular triangulation of the input in exact arithmetic, ties broken by a consistent perturbation; on the alpha path CGAL's rule, so the complex is GUDHI's exact alpha complex simplex for simplex. Values and pairs change where the old triangulation was not the input's (the recorded GUDHI cohomology pairs are unchanged) |
| `alphaComplex`, `alphaPersistence`, `delaunayCechComplex`, `cechPersistence` on nearly flat points that are not exactly flat: planes and lines with decimal coefficients, sheets thinner than about 1e-11 of the extent (2026-10-17) | flattened by the affine rank's tolerance and built in 2D or 1D on rounded projections | built at the exact rank (3D or 2D), as GUDHI's exact alpha complex: alpha adds simplices at very large values, Delaunay–Čech at their enclosing radii; far slower (87 times the instructions on 20,000 points of a decimal plane); `flatTolerance: 1e-11` flattens as before (the same decisions, not the same values: the exact complex of the projected points, with `flattened`) |
| `kFoldCoverComplex`, `kFoldCoverPersistence`: large finite radii (2026-10-17) | squared radii above four times the bounding-box diagonal squared became Infinity | retain finite radii within 2^-44; `squaredRadiusBound` is informational and `clampedCells` counts only non-finite cells |
| `kFoldCoverComplex`, `kFoldCoverPersistence` on near-degenerate clouds (2026-10-17, fixes #77) | rounded input translation and rounded level sites could silently change the mosaic | exact translations and subset lifts; corrected mosaics and some different diagnostics/refusal texts; near-spheres can succeed without exact enumeration; radius accuracy remains 2^-44 |
| `kFoldCoverComplex`, `kFoldCoverPersistence` on degenerate clouds (lattices, jittered lattices, near-spheres) (2026-10-17) | level triangulations regular for rounded lifted sites | exact ones: other redundant-site counts and refusal texts, more lattice builds answered (597 instead of 562 on the exact reference's survey), the exact enumeration's mosaic on the recorded jittered FCC and near-spherical clouds |
| The triangulation entry points with weights spanning more than the double range, coordinates near the largest double, or exact lifted tests whose expansion products could underflow (2026-10-17) | a `RangeError` "input outside the range of the exact predicates" (the lift took `max w - w`, and the centring could overflow) | built (integers decide where expansions could underflow); a new `RangeError` for weights whose bits reach below 2^-1074 once scaled with the coordinates |
| `cechComplex` (points in dimension 1 to 4), `cechPersistence`, `delaunayCechComplex`: every value (2026-10-17) | the C++ rule's radii: containment with a relative slack of 1e-10 and an elimination that dropped points at a relative pivot of 1e-12 (acute needle triangles 8,192 ulps off, a tetrahedron at 1e12 off by 1.5e-8); within a few ulps on general input | within 2^-44 of the exact smallest enclosing ball's radius (its nearest double outside [2^-1021, 2^1023)): last bits change on general input, orders and diagrams on lattices and near-cospherical points (CHANGELOG "Čech and Delaunay–Čech values have a stated accuracy") |
| `cechComplex`, `cechPersistence`, `delaunayCechComplex` with differences beyond about 2^±511 (squared lengths outside the double range) (2026-10-17) | radii of 0 (small scales: the full Čech complex kept every simplex within its dimension cap) or `+Infinity` (large: it kept only the vertices); NaN radii dropped simplices or made `delaunayCechComplex` refuse with a `RangeError` "delaunay_cech: an enclosing-ball radius is NaN ..." | the nearest double of each radius; no value is NaN and that refusal is gone |
| `alphaComplex`, `alphaPersistence`, `kFoldCoverComplex`, `kFoldCoverPersistence`: every value (2026-10-17) | the radii of an elimination on the Gram system: off by up to 1.1e-6 relatively on 10,000 uniform points and 3.0e-5 on 100,000 (near-flat tetrahedra of the hull), more on near-flat input; k-fold radii up to 2.9e-10 | within 2^-44 relatively of the exact value (the nearest double outside the normal range): last bits change everywhere, orders at a cutoff and diagrams on near-flat input and on lattices (CHANGELOG "alpha and k-fold values have a stated accuracy") |
| `alphaComplex`, `alphaPersistence` with weights or coordinates whose squared radii leave the double range (one weight near 2^1022 or 1e200 on a small cloud; coordinates near 1e154) (2026-10-17) | a `RangeError` "weighted alpha complex: N filtration value(s) are NaN ..." | the complex, its values the nearest doubles of the exact ones: `+Infinity` or `-Infinity` beyond the range. No value is NaN. Code that caught the `RangeError` to detect such input can test for infinite values instead |
| `alphaComplex`, `alphaPersistence` on exactly coplanar input with three or more collinear points on the border of the hull (2026-10-17) | zero-area triangles and their long edges, at `+Infinity` (before the accuracy contract, at finite values from a sphere the middle point is not on) | left out: they are not in the alpha complex (GUDHI's exact alpha complex does not list them either); counts per dimension fall by those simplices |
| `alphaComplex`, `alphaPersistence`, `kFoldCoverComplex`, `kFoldCoverPersistence` with values below 2^-1021 or above 2^1023 (2026-10-17) | the k-fold radius rounded in the scaled cloud's units and again when scaled back (an edge of (1/2 + 2^-56) 2^-1074 came out as 0) | the nearest double of the exact value, rounded once (Number.MIN_VALUE for that edge) |
| `kFoldCoverComplex`, `kFoldCoverPersistence` on clouds far from unit scale (below about 1e-150 or above about 1e150; 2026-10-16) | a refusal as rank 0 or rank 1, another complex (1e-160), cells at `+Infinity` below the bound (1e153), and `diagnostics.exactSignFallbacks` counts that depended on the scale | the complex of the cloud at unit scale with every value times the scale squared, rounded once; the diagnostics of the unit-scale cloud |
| `alphaComplex`, `alphaPersistence` (3D input) with two or more points at one position and different weights (2026-10-15) | the copy Geogram's randomized order inserted first was the vertex, whatever its weight: a wrong regular triangulation, and a different one between calls | the heaviest copy is the vertex and the others are hidden, as in CGAL and GUDHI; equal weights keep the smallest index (GUDHI keeps the last) |
| `alphaComplex`, `alphaPersistence` on coplanar input, `delaunayCechComplex`, `cechPersistence` on 2D or coplanar input, with four or more cocircular points (2026-10-15) | Geogram's 2D tie rule, not a consistent perturbation: one of the valid triangulations, which on the alpha path changed between calls | the triangulation the consistent rule picks, the same on every call; it can list other triangles than before; on the 13 inputs checked, the same counts and the same diagram bit for bit |
| `alphaComplex`, `alphaPersistence` on coplanar input with points at one position and different weights (2026-10-15) | the first copy inserted was the vertex | the heaviest copy is the vertex, as in 3D |
| `alphaComplex`, `delaunayCechComplex`, `cechPersistence` with coordinates beyond about 2^512 or below 2^-537 in magnitude (2026-10-16) | the affine rank came from squared norms that overflowed or underflowed: a 3D cloud was taken for a line or a point | the rank of the cloud at unit scale |
| `alphaComplex`, `delaunayCechComplex`, `cechPersistence`, the k-fold cover with coordinates whose centring overflows; the k-fold cover with a coordinate whose lowest set bit lies more than 2^177 below the largest magnitude, or with centred coordinates from 2^1021 (2026-10-16) | a complex of hidden sites, or a k-fold cover computed without a guarantee of exact signs | a `RangeError`: "input outside the range of the exact predicates: …" |
| `alphaComplex`, `alphaPersistence`, `delaunayCechComplex`, `cechPersistence` (dimension 1–3) on a few points far from the origin (about 1e7 and beyond, extent near 1) (2026-10-16) | the rounded centroid made the affine rank too high: an `Error` "full-rank input produced no tetrahedra (unexpected)" or "planar input produced no triangles (unexpected)", or two points without their edge | the complex of the points at their exact rank |
| `alphaComplex`, `alphaPersistence` on collinear input with two or more points equal in position and weight (2026-10-15) | the copy `std::sort` (not stable) happened to put first was the vertex | the smallest index is the vertex, as on the 2D and 3D paths; values can differ in the last bits (a power sphere is computed from the simplex's lowest-numbered vertex) |
| `alphaComplex`, `delaunayCechComplex`, `cechPersistence`, the k-fold cover (3D input) with coordinates beyond about 1e80 or below 1e-80 in magnitude (2026-10-15) | Geogram's exact arithmetic overflowed or underflowed: points left out of the triangulation, or an error "full-rank input produced no tetrahedra (unexpected)" | the triangulation of the same cloud at unit scale (the sites are scaled by a power of two first) |
| `kFoldCoverComplex`, `kFoldCoverPersistence` at k >= 2 on exactly degenerate input (five or more cospherical points, four coplanar ones) and on clouds near the bottom of the double range (2026-10-16) | on some of it, a complex that is not the order-k mosaic (holes, overlaps, flat tetrahedra, wrong values, spurious homology) | the exact enumeration decides: the order-k mosaic, or the refusal for exactly cospherical points |
| `kFoldCoverComplex`, `kFoldCoverPersistence` with three or more copies of one point (2026-10-15) | the refusal named two of the copies, which two depending on the C++ sort | it names the two smallest indices of the first repeated position (lexicographically by coordinates) |

## `@topolab/tda-wasm/mapper`

| 0.2 | 0.3 |
|---|---|
| `computeMapper(points, dimension, options)` (root or `tda-wasm/mapper`) | `mapper({ coords, d }, options)` from `@topolab/tda-wasm/mapper` only |
| `buildIntervalCover`, `buildNerve`, `evaluateLens`, `lensRange`, `makeClusterer`, `pullBack`, `squaredDistance`, `thresholdComponents`, `validateCoverOptions`, `MAPPER_ENGINE`, `MAPPER_MILESTONE`, `MAPPER_NOTES` | internal |
| `MAPPER_SCHEMA_ID` and the record types | unchanged |
| `mapper(points, options)` with nothing loaded (pure TypeScript until 2026-10-15) | `await load()` first (`load` is exported from `@topolab/tda-wasm/mapper` and from the root; it is the same module); before it, `mapper` throws `Error('@topolab/tda-wasm is not loaded: await load() first')`. The records are unchanged, bit for bit |
| `provenance.engine: "tda-wasm"` in a record | `"@topolab/tda-wasm"` |
| `Error` for every refusal | `TypeError` / `RangeError` naming the option (`cover.intervals`, `filter.axis`, `cluster.epsilon`, …) |

## Behaviour changes after 0.3.0

Same calls, different results. Each row names the change in `CHANGELOG.md`.

| Function | 0.3.0 | Now |
|---|---|---|
| `wings`, `wingComplex`, `wingPersistence` with `normals: k` | the k nearest neighbours of a point among tied distances, and the order of the fit's sums, were left to the C++ library (`std::nth_element`) | the k smallest (squared distance, index) pairs, ascending: lower indices win ties. Normals on clouds with tied neighbour distances can differ from 0.3.0, flips included; elsewhere the last bits can move. Pass 0.3.0's `wings(...).flatMap((w) => w.normal)` as `normals` to rebuild a 0.3.0 complex (2026-10-15) |
| `boxFiltration`, `boxFiltrationPersistence` with a step count m (extent over `stepSize`, plus one) past 2^31 − 1, or boxes past 2^28 − 1 doubles | `numSteps: -2147483648` and no edges, `maxSteps` ignored; or `Error('vector')` | `maxSteps` caps m first; an uncapped m past 2^31 − 1 is a `RangeError` ("step size too small"); too many boxes an `Error` naming the count (2026-10-15) |
| `boxFiltration`, `boxFiltrationPersistence` whose boxes (up to 2^28 − 1 doubles) cannot be allocated | `Error('std::bad_alloc')` | `Error` "box_filtration: the boxes of N points at S steps do not fit in memory; raise the step size or cap the steps" (2026-10-16) |
| `wingComplex`, `wingPersistence` when the pair births do not fit in memory | `Error('std::bad_alloc')` | `Error` "input too large: wing_complex: the pair births of N points do not fit in memory (M kept so far); set maxEpsilon or use fewer points" (2026-10-16) |
| `wingComplex`, `wingPersistence` with about 16,000 points or more (n²/2 · 16 B past 2 GiB) | `Error('std::bad_alloc')` whatever `maxEpsilon` was | built when the edges kept by `maxEpsilon` fit; otherwise the flag builder's "input too large" `Error` (more than 2^25 edges) or the out-of-memory `Error` above (2026-10-16) |

## The module is built with wasm-bindgen (2026-10-16)

No call changes: every function takes the same arguments and returns the
same results, and refuses the same inputs with the same class and message
(checked call for call on the whole test suite before the switch; CHANGELOG
2026-10-16).

| What | Before | Now |
|---|---|---|
| The built files | `dist/tda.mjs` (Emscripten glue) and `dist/tda.wasm` | `dist/pkg/tda_wasm.js` (wasm-bindgen glue) and `dist/tda.wasm`; neither glue is exported, `@topolab/tda-wasm/tda.wasm` is unchanged |
| Building from source | Emscripten 4.0.15 and Rust's `wasm32-unknown-emscripten` target | Rust's `wasm32-unknown-unknown` target, wasm-bindgen-cli 0.2.128 and binaryen's `wasm-opt`; no Emscripten |
| WebAssembly features the module needs | SIMD and exception handling | SIMD, bulk memory and reference types; no exception handling |
| Initial memory of a loaded module | 16.2 MiB (259 pages) | 1.1 MiB (18 pages) |
| A raw call outside the API (`module()` of `dist/load.js`, internal) that is refused | a `WebAssembly.Exception` | the `RangeError` or `Error` itself |

Collinear alpha inputs at extreme finite scales now retain their exact hull
vertices and edges instead of silently dropping interior sites in release
builds (or panicking in debug builds). The API is unchanged.

## Allocation errors (unreleased)

| What changed on 2026-10-19 | Before | Now |
|---|---|---|
| Main and ladder declared maximum | 2 GiB | 4 GiB; hosts may refuse growth earlier |
| `CapacityDetails.limitBytes` on recorded growth refusal below the declaration | Declared module maximum | Reached memory size; fit estimates use it. New `declaredMaxBytes` retains the declared maximum. The message names both limits. |

Catch `error.code === 'TOO_LARGE'` rather than matching text or treating every
`RangeError` as OOM. Import `CapacityError` and `CapacityDetails` for the typed
fields below. Applications no longer call `load()` after an engine trap;
instance handles must be recreated after recovery. Native API signatures are
unchanged from the pinned base.

## WebAssembly allocation failure and recovery

Every engine call is guarded, including main-module, Mapper, ladder and
CPU preprocessing calls used by WebGPU where those modules are present.
A wasm-only global allocator delegates to Rust's current `System` allocator.
On a null allocation or realloc it writes requested bytes, alignment, function
id, current large-stage id and committed wasm pages into a fixed static record before Rust aborts with
`unreachable`. No string or heap allocation is needed to write the record.
Core numerical algorithms retain their ordinary allocations.

The JavaScript call boundary reads that record from the trapped instance,
replaces the instance synchronously using its already compiled
`WebAssembly.Module`, and throws `RangeError` with `code: 'TOO_LARGE'`.
Recovery does not fetch or compile the module again. The next small call works
without `load()`. A trap with an empty allocation record is an internal `Error`
with the original `WebAssembly.RuntimeError` as its cause, after recovery.
Prepared complexes and all raw instance handles become invalid; old finalizers
cannot free pointers in the replacement instance. Already copied results survive.

`CapacityError.details` includes `function`, `phase`, `requestedBytes`, `input`,
`parameters`, `memoryBytes`, `committedBytes`, `inUseBytes`, `limitBytes`, `declaredMaxBytes` and
`allocationLimitBytes`. Recorded allocator failures additionally give `alignment`,
`functionId`, `phaseId` and `recoveryMilliseconds`. Phase `allocator` means the
precise internal structure is unknown. `requestedBytes` is the requested total
buffer capacity, including on realloc. `memoryBytes` and `committedBytes` are
committed linear memory, including freed allocator space; live usage is unknown,
so `inUseBytes` is `null`. The error states both the module maximum and, when
relevant, the wasm32 per-allocation ceiling (`isize::MAX`, 2,147,483,647 bytes).

On a recorded allocator refusal below the declared maximum, when the request
still fits the remaining declared address space, `limitBytes` is the memory size
reached and `declaredMaxBytes` remains the module maximum. Fit estimates use the
reached size. The message says, for example, `this browser refused to grow
WebAssembly memory beyond 2.00 GiB (declared maximum 4.00 GiB)`. Reached pages
are an observed retry budget, not an exact permanent host ceiling. Layout
capacity refusals and JavaScript result-copy errors do not establish a lower
WebAssembly limit; their `limitBytes` remains the declared maximum.

Input-copy reservations and checked result-copy failures can throw the same
error without replacing the instance. Messages use binary sizes such as
`1.00 GiB requested; 1.00 GiB committed (live usage unknown) of a 4.00 GiB maximum`;
exact byte counts remain in details. Large-stage entry stores one phase id;
examples include `edge list`, `coboundary columns`, `Delaunay triangulation`,
`filtration`, `boundary matrix`, `cost matrix` and `transport plan`.

Where a growth model is available, `details.estimatedMaxInput` is a rounded-down
fresh-instance estimate, labelled by `estimateUnit` and (for grids/matrices)
`estimatedInputShape`. `estimateMethod` states the growth, failed-request scaling,
working-set allowance and exclusions. `capacityReference`, when present, is the
measured capacity-benchmark success for the explicitly labelled uniform-data parameters.
It is not a universal input limit. Discard retained handles before retrying;
fragmentation and later data-dependent reductions can lower capacity. Tests
actually execute every offered estimate in a real 64 MiB variant. Data-dependent
geometry, finite-threshold Rips and reductions without a fixed storage model
omit whole-input estimates and give the reason. A single-buffer ceiling in
`capacityEstimate` remains distinct from this estimate. See
[FIT_ESTIMATES.md](FIT_ESTIMATES.md) for the per-export laws and omissions.

Native Rust allocation failure follows the OS: infallible allocation failure
aborts the process, and the OS may kill it. Existing fallible `Result` refusals
remain where already present; there is no package-wide native recovery promise.
Native builds have no wasm32 address-space limit. This contract covers a live
JavaScript host and WebAssembly memory exhaustion. It cannot recover an OS kill,
a JavaScript engine terminating on host heap exhaustion, or failure to allocate
even the replacement instance and its JavaScript error object. JS-only input
materialization and GPU device-memory errors retain their existing contracts.
The wasm allocator record is for single-threaded, unshared-memory builds.


### Checked WebAssembly capacity overflow

Large up-front vector reservations, repeated buffers, resizes and known-length
collections check their byte count before Rust constructs a wasm32 Layout.
The arithmetic is wide before multiplication or narrowing. A refusal records
requested bytes, alignment, phase and committed pages without allocating, then
uses the existing instance-recovery path. It reports `RangeError` with
`code: 'TOO_LARGE'`, `details.capacityOverflow: true`, and the single-allocation
ceiling of 2,147,483,647 bytes as `limitBytes` (or a lower declared module maximum).
`declaredMaxBytes` still identifies the module maximum. Amortized reserves also
check the capacity Vec would request after doubling. Unknown traps with neither
record remain internal errors. Existing native allocation calls and numerical
fixtures are unchanged; native infallible OOM may still abort.

The checked ceiling describes one buffer, not the whole live working set.
Geometry and zigzag still omit whole-input fit estimates because their later
allocations depend on the data. A live JS host and memory for recovery are still
required; this does not promise survival of host heap termination or an OS kill.

`zigzagPersistence` also accepts `{ records: Float64Array, withValues?: boolean }`.
Each operation is `[kind, cell, dim, value, boundaryLength, ...boundary]`, where
kind 0 inserts and kind 1 removes (removals use dimension 0 and no boundary).
`withValues` defaults to false. The Rust engine applies the same validation and
returns the same pairs as the object form. The wrapper scans headers with constant
JS heap space and passes the typed array directly to the binding; it does not
expand operation or boundary objects. Generate large packed inputs directly.
The object form refuses with `TOO_LARGE` before allocating its extra packed
record copy when even the five-field-per-operation lower bound exceeds a
conservative 1 GiB JavaScript conversion budget. `details.phase` is
`input-conversion`, `requestedBytes` is that lower bound, and `limitBytes`
is the policy budget, not a measured host heap ceiling. Generate large
packed inputs directly; construction of caller-owned objects can itself
exhaust the host heap before the API is called.

With the 4 GiB check's exact inputs, 16,777,216 weighted 3D alpha points now refuse the
3,758,096,384-byte Delaunay cell buffer as `TOO_LARGE`. The 8,388,608-vertex
zigzag path also refuses with `TOO_LARGE` when passed as packed records, without
the 4 GiB check's caller-side unpacking. Node 24, Chrome and Playwright WebKit checks
verify both refusals and a working next small call. These are behavior checks,
not a new capacity sweep or a physical-device claim; the tables of the 4 GiB check retain
their historical input form and measurements.
