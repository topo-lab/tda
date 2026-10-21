# `@topolab/tda-wasm` specification

Spec-driven development contract. Changes land only if they satisfy a requirement here (or amend this spec first).

- **Status:** v0.3.0, unreleased: no v0.3.0 tag or release, and not published
  to npm (`"private": true` in package.json until it is). Install by building
  from source (README, Development); the README's `npm install` line is for the release. docs/MIGRATION-0.3.md maps every 0.2 call to its 0.3
  replacement; nothing of the 0.2 API is kept.
- **License:** MIT. CGAL is removed; every statically linked dependency is
  permissive (the Rust standard library MIT/Apache-2.0, the LEMON-derived
  pivot of `rust/ot-diagram/src/emd.rs` BSL-1.0; Hera and
  Ripser were removed on 2026-10-05, GUDHI and the Boost headers it brought
  the same day, NFR-7). The build MUST NOT reintroduce a copyleft dependency.
- **Spec date:** 2026-08-27 (CGAL removal and MIT relicense); amended
  2026-10-05 (no GUDHI in the module) and 2026-10-11 (the 0.3 API, §3)

## 1. Purpose

WebAssembly build of selected TDA algorithms: geometry and persistence in a Rust core (`rust/tda-core`, `rust/ot-diagram`, `rust/musl-math`; every builder since 2026-10-15) and its wasm-bindgen bindings (`rust/tda-wasm`, since 2026-10-16; until then C++ Embind bindings in historical `src/persistent_cohomology.cpp` over the same core), behind a TypeScript API of plain functions (§3). The repository has no C or C++ since 2026-10-16: the C++ geometry first written in `src/geom/` was kept as test oracles in test/native until then and is on the branch `archive/cpp` (tag `archive/cpp-2026-10-16`); main keeps the fixtures recorded from it. No GUDHI header is compiled in (since 2026-10-05; NFR-7); one file, `rust/tda-core/src/geometry/sampling.rs`, is an edited port of GUDHI's `choose_n_farthest_points` (MIT, with GUDHI's notice), and GUDHI is otherwise a development-time oracle. This is not a GUDHI port.

Own engines that replaced GUDHI's on 2026-10-05 (stable): cubical (cells from the Rust core; 2D/3D persistence in the Rust core, other dimensions by our reducer), persistent cohomology (`archive/cpp:test/native/twist_persistence.hpp`, since 2026-10-11 its Rust port `rust/tda-core/src/persistence`, for `persistence`, every builder's `…Persistence` function, zigzag's cone filtrations and the module's internal `getPersistentPairs`), zigzag (insert and remove; the FastZigzag conversion reduced by cohomology, `archive/cpp:test/native/zigzag_fast.hpp`, since 2026-10-11 its Rust port `rust/tda-core/src/zigzag.rs`; the two C++ files were oracles in test/native until 2026-10-16 and are on the branch `archive/cpp` since, their outputs recorded as fixtures); no simplex tree (builders hand their complexes to the Rust core). Permissive reimplementations, first in C++ (`src/geom/`) and in the Rust core since 2026-10-15 (stable, pinned to the former CGAL build by recorded fixtures): weighted alpha, Cech, Euclidean weak witness, and the k-fold cover (order-k Delaunay mosaic; pinned to the geoo89/rhomboidtiling oracle instead, which is a fixture GENERATOR only and is never vendored or linked). Rust (`rust/`, linked into the wasm since 2026-10-05, through the C ABI crate archive/cpp:rust/tda-core-c until 2026-10-16 and through `rust/tda-wasm` since): Rips persistence (`ripsPersistence`), cubical persistence of 2D and 3D grids and, since 2026-10-11, the persistence reducer in `rust/tda-core`, and the exact bottleneck and Wasserstein distances (`diagramBottleneck`, `diagramWasserstein`) in `rust/ot-diagram`, which since 0.3.0 is ot-wasm's ot-core code copied verbatim (the bottleneck is pinned to the CGAL-backed values the former `src/geom` solver was pinned to). Experimental: the Rips complex (Rust core; the simplices and values of GUDHI's `Rips_complex`), representatives of Rips bars in the Rust core (`ripsPersistence` with `representatives` — cycles for finite bars or cocycles for every bar; see docs/RIPS_REPRESENTATIVES.md and FR-8), volume-optimal cycles via the Obayashi 2018 §5 merge-tree for (n-1)-homology on convex triangulations in R^n only (`volumeOptimalCycles`; clean-room, no HomCloud; see docs/VOLUME_OPTIMAL_CYCLE.md), Mapper as a second instrument (`mapper` from `@topolab/tda-wasm/mapper`, src/mapper/, pure TypeScript, `topolab.mapper.v1` nerve 1-skeleton — not a filtration, not in the wasm; see FR-7), Rips-type ellipsoid complex (`rust/tda-core/src/ellipsoid`, a port of `archive/cpp:test/native/ellipsoid_complex.hpp`, now on the branch `archive/cpp`, 2D/3D, oracled against external implementations rather than a CGAL predecessor), the ellipsoidal Cech complex (`rust/tda-core/src/ellipsoid/cech.rs`, a port of `archive/cpp:test/native/ellipsoid_cech.hpp`, now on the branch `archive/cpp`, 2D/3D, a true nerve; oracled against the source paper's own published number, against the Euclidean Cech complex in the isotropic limit, and against an independent primal verifier), the 2D curvature-adaptive wing complex (written from Weng–Zhao 2026, no reference implementation available; flag / Rips-type, never a nerve; 2D only; pinned to independent oracles, ported from the native C++ tests to `rust/tda-core/tests/wing_oracles_from_native.rs`, not the former CGAL build), the box filtration (written from Alvarado–Gupta–Krishnamoorthy 2024, whose reference repository returned 404 on 2026-09-01; a nerve by Helly for boxes; 2D/3D point cover; step-quantized values; pinned to independent oracles, ported from the native C++ tests to `rust/tda-core/tests/box_oracles_from_native.rs`), the coupled alpha complex (planar, two colours, at most 24 points), and, in the Rust core since 2026-10-15 (`rust/tda-core/src/representations`, pinned to outputs recorded from the C++ and TypeScript they replaced), Betti numbers and curves, landscapes, and persistence images.

Client-side in browser, worker, or Node. MIT; GUDHI (Inria) credited as the reference the tests compare against.

Facet preparation may use a dense edge-position table only with at most
65,536 u32 entries and at most four entries per actual edge. Sparse and larger
blocks retain binary search. Edge boundaries may emit their vertex ordinals
directly in omission order. The representation must preserve every facet
position, closure refusal and canonical array; it changes no numerical contract.
See `docs/PERFORMANCE-INVESTIGATION-20261013.md`.

## 2. Current state (as-is)

API: the 0.3 surface of §3, package `@topolab/tda-wasm` with the entry points `.`, `./mapper`, `./ladder`, `./tda.wasm`, `./ladder.wasm` and `./package.json`.
Build: scripts/build_wasm.sh builds `dist/tda.wasm` and its glue `dist/pkg/tda_wasm.js` (wasm-bindgen 0.2.128, wasm-opt -O3, then scripts/f64_lane_reads.mjs, which reads every f64x2 lane through an i64x2 lane for Rosetta for Linux, 2026-10-17; until 2026-10-16 scripts/build_ph.sh built `dist/tda.mjs` and `dist/tda.wasm` with Emscripten, `persistent_cohomology.*` until 0.3.0); scripts/build_ladder.sh builds `dist/ladder/`. The release `dist/tda.wasm` is 1,253,156 bytes as the wasm-bindgen module (2026-10-16; gzip -9 465,360, brotli -q 11 359,194; the Emscripten module of the same tree 1,351,223); before that, as the Emscripten module: 1,342,835 bytes without Geogram (2026-10-16; gzip -9 506,386; the regular triangulations in Rust), 1,591,627 bytes with the Rust zigzag engine (2026-10-12; gzip -9 584,408, brotli -q 11 439,223; BUILD_MODE=release, Emscripten 4.0.15, Rust 1.98.1; 1,616,786 bytes with the Rust persistence reducer on 2026-10-11, gzip -9 589,411, brotli -q 11 441,443; the 0.3 build before it 1,591,401 bytes, 1,616,065 bytes on 2026-10-10, 1,616,124 before Geogram's node.js mount block was removed, issue #21); every change to the module records its size in CHANGELOG.md. Release builds strip local checkout paths from the binary (`--remap-path-prefix`). No CGAL headers required.
Tests: `npm test` checks the copies of `rust/ot-diagram` (`scripts/sync-ot-diagram.mjs --check`) and runs the Node tests (the WASM-backed cases need a built `dist/`); 2,002 tests on 2026-10-11 (1,896 on 2026-10-10, before the 0.3 API). The diagram distances are tested in `cargo test` against the copy (`rust/ot-diagram/tests/diagram_distances.rs`: GUDHI/POT, Hera and a brute force over partial matchings) and through the module; the routed engines are pinned to an oracle recorded from the engine before the routing (`test/engine_routing.test.mjs`). Zigzag JSON GT is insert-only SimplexTree. Alpha golden is weighted 3D (29 simplices). Native: until 2026-10-16, 29 C++ test binaries in test/native (333 `TEST()` cases on 2026-10-16) checked the C++ oracles and the Rust core under ASan/UBSan; they are on the branch `archive/cpp`. Each was replaced by a recorded fixture or a Rust port in `cargo test --workspace` before the C++ left main: the CGAL-generated values, the C++ outputs, GUDHI's diagrams and the rhomboidtiling data are fixtures under `rust/tda-core/tests/fixtures/`, and the independent oracles of the wing, box, ellipsoid, coupled alpha and k-fold families are Rust tests.
CI: Node 22 and 24. The wasm is built without GUDHI or Boost headers and the build refuses to reach one (NFR-7); the native GUDHI-oracle tests skip in CI and run where GUDHI is installed. Native geometry tests run before the WASM build. The TypeDoc reference is built with warnings as errors.
Packaging: not on npm; `"private": true` blocks an accidental `npm publish`. On a `v*` tag, CI attaches `tda-wasm-dist.tar.gz` (`dist/`, LICENSE, THIRD_PARTY_LICENSES.md and the vendored licence files) to that tag's GitHub release.
Docs: README honesty pass 2026-08-17. Benchmarks re-measured 2026-08-28 on the CGAL-free build (benchmarks/RESULTS.md, RESULTS_COMPARISON.md).
Known gap: Rips marshalling (issue 6). Not a speed boast.
Numerics: triangulation combinatorics are exact (filtered exact predicates with symbolic perturbation: the Rust core's regular triangulations, following Geogram's conventions, whose BSD-3 notice THIRD_PARTY_LICENSES.md carries); filtration VALUES in `rust/tda-core` are double precision, with degeneracy detected by relative tolerance rather than by an exact kernel — the same class of caveat the former CGAL Epick_d path carried. Exactly degenerate input (coplanar, collinear, coincident) is handled by explicit lower-rank code paths. Coefficient fields are exact up to `2^31 − 1` (§3). `diagramWasserstein` is exact (ot-core's network simplex on the diagonal-augmented transport problem) and has no size limit: a problem too large for the module's memory fails (WASM_HONESTY.md, row "Wasserstein: size limit"). There is no approximate Wasserstein distance (the greedy methods were removed in 0.3.0).
Ordering: every builder lists its simplices in the documented order (by value, `-0` equal to `+0`; then by dimension; then lexicographically on the increasing vertex lists), each simplex listing its vertex ids in increasing order, part of the API since 0.3.0 for every builder (until then the weighted alpha and Delaunay–Čech builders listed a simplex tree's order). The order is a function of the complex. Since the Rust triangulations (2026-10-15) the complex itself is reproducible call to call on all input, cospherical and cocircular lattices and repeated points included (before them, Geogram's randomized insertion order could pick another valid triangulation of such input on each call on the weighted alpha path — see WASM_HONESTY.md, row "Reproducibility").

## 3. Public surface (0.3)

The exported surface below is the public contract (FR-1). `src/index.ts`, `src/ladder.ts` and `src/mapper/index.ts` are its source, and their JSDoc is the reference (`npm run docs`, `npm run docs:api`).

### 3.1 Entry points

| `exports` key | File | What it is |
|---|---|---|
| `.` | `dist/index.js` | `load`, `unload`, `isLoaded`, `version` and every function of §3.3 |
| `./mapper` | `dist/mapper/index.js` | `mapper`, `load` (the root's), `MAPPER_SCHEMA_ID` and the `topolab.mapper.v1` record types; computed by the module (the Rust core), so `load()` first |
| `./ladder` | `dist/ladder.js` | the commutative-ladder engine, a module of its own with its own `load`, `unload`, `isLoaded`, `version` (docs/LADDER.md) |
| `./tda.wasm` | `dist/tda.wasm` | the module `load()` reads by default |
| `./ladder.wasm` | `dist/ladder/tda_ladder_bg.wasm` | the module the ladder's `load()` reads by default |
| `./package.json` | `package.json` | |

Every other built file is private.

### 3.2 Loading

`await load(source?)` once, before the functions that need the module. `source` is a URL or `Request` (or a URL string), a fetch `Response` (or a promise of one), the bytes (`BufferSource`) or a compiled `WebAssembly.Module`. Without it, `tda.wasm` next to the package's code is read: from the file in Node, by `fetch` in a browser, where bundlers that understand `new URL(…, import.meta.url)` resolve it. A second `load` while one is in progress or done returns the same promise and ignores `source`; a failed load is not kept, so a later call can retry. `unload()` drops the module so that its memory can be reclaimed; results already returned are copies and stay valid. `isLoaded()` says whether a load has resolved and no unload followed; `version()` is the package version the module was built as. Before `load` resolves, the functions that need the module throw `Error('@topolab/tda-wasm is not loaded: await load() first')`. `load()` writes nothing to `globalThis`, and bytes or a compiled module are used without reading `Request`, `Response` or `fetch`. `@topolab/tda-wasm/ladder` has the same four functions for its own module. Pure TypeScript, no load needed: `pointCloud`, `materialize`, `flatten`, `insertOp`, `removeOp`, and `mapper`.

### 3.3 Functions

Functions are named for what they return: `xComplex` a filtered complex, `xPersistence` a persistence diagram, `diagramX` a distance between two diagrams; variants are options. Required options are marked; the others show their default.

| Function | Input | Options | Scale |
|---|---|---|---|
| `ripsComplex` | point cloud or `{ distances }` | `maxEdgeLength` (required), `maxSimplexDim = 3` | `edgeLength` |
| `cechComplex` | point cloud, at least 2 points | `maxRadius` (required), `maxSimplexDim = 3` | `radius` |
| `delaunayCechComplex` | point cloud, `d` 1 to 3 | `maxRadius` (required), `maxSimplexDim = 3` | `radius` |
| `alphaComplex` | point cloud, `d = 3` | `weights` (all 0), `maxSquaredRadius = Infinity` | `squaredRadius` |
| `coupledAlphaComplex` | point cloud, `d = 2`, at most 24 points | `colors` (required, 0 or 1), `maxSquaredRadius = Infinity`, `maxSimplexDim = 3` (0 to 3) | `squaredRadius` |
| `witnessComplex` | point cloud | `landmarks`, `maxSquaredRelaxation` (both required), `maxSimplexDim = 3` | `squaredRelaxation` |
| `kFoldCoverComplex` | point cloud, `d = 3`, at least `k + 3` points | `k` (required), `maxSquaredRadius = Infinity`, `maxSimplexDim = 3` | `squaredRadius` |
| `ellipsoidRipsComplex` | point cloud, `d` 2 or 3 | `neighbors`, `axes` (both required), `maxEdgeLength = Infinity`, `maxSimplexDim = 2` | `edgeLength` |
| `ellipsoidCechComplex` | point cloud, `d` 2 or 3 | `neighbors`, `axes` (both required), `maxRadius = Infinity`, `maxSimplexDim = 2` | `radius` |
| `wingComplex` | point cloud, `d = 2` | `q`, `theta`, `normals` (all required), `maxEpsilon = Infinity`, `maxSimplexDim = 3` | `epsilon` |
| `boxFiltration` | point cloud, `d` 2 or 3 | `stepSize`, `growth` (both required), `maxSteps` (the paper's m), `maxSimplexDim = 3`, `boxes = false` | `growthRadius` |
| `cubicalComplex` | grid | — | `value` |

`kFoldCoverComplex` adds `mosaicVertices` and `diagnostics` to the complex, `boxFiltration` its grid (`numSteps`, `stepSize`, `growth`, `maxBirthStep`, `numEdges`), `diagnostics` and, with `boxes: true`, `boxes`. `ellipsoids(points, { neighbors, axes })` and `wings(points, { q, theta, normals })` return the shapes the ellipsoid and wing complexes are built from, for drawing (FR-6).

Persistence:

- `persistence(complex, { coeff = 2 })`: the diagram of a complex a builder returned or the caller built (closed, monotone; anything else is a `RangeError` naming the simplex); homology up to the complex's top dimension.
- `ripsPersistence(points | { distances }, { maxDim = 1, maxEdgeLength = Infinity, coeff = 2, representatives })`: H_0 to H_maxDim (`maxDim` 0 to 9) without building the complex; `representatives` (`true` or `{ kind: 'cycles' | 'cocycles', dims }`) adds `result.representatives` (FR-8).
- `cechPersistence`, `alphaPersistence`, `kFoldCoverPersistence`, `ellipsoidRipsPersistence`, `ellipsoidCechPersistence`, `wingPersistence`, `boxFiltrationPersistence`: the builder's options plus `coeff = 2` and `complex = false`; with `complex: true` the result's `complex` is exactly what the builder returns, extras included. `cechPersistence` computes on the Delaunay–Čech complex for points in dimension 1 to 3. Homology up to `maxSimplexDim` (alpha: up to 3). An empty complex gives an empty diagram.
- `cubicalPersistence(image, { construction = 'T', coeff = 2 })`: `'T'` or `'V'` (2-D only); homology up to the number of axes.
- `zigzagPersistence(ops)`, with `insertOp(cell, boundary, dim, value?)` and `removeOp(cell, value?)`: over Z/2; `indexPairs[k]` on operation indices, and `pairs[k]` on the operations' values when every operation has one (some with and some without is a `RangeError`).
- `volumeOptimalCycles(complex, { dim, pair? })`: experimental (FR-9).

Reading diagrams: `bettiNumbers(diagram, t)`, `bettiCurve(diagram, grid)`, `persistenceLandscape(pairs, { grid, layers = 1 })`, `persistenceImage(pairs, { resolution, bounds = 'auto', sigma = 0.1, weightPower = 1 })`, `diagramWasserstein(D, E, { order, internalP = Infinity })` (`order` required, finite, at least 1) and `diagramBottleneck(D, E)`. The last four take one dimension's pairs, `D.pairs[k]`; the two distances return `{ distance, matching }` and run the code of `@topolab/ot-wasm`, with its checks and messages.

Helpers: `pointCloud(rows)` (nested arrays to a point cloud), `materialize` (objects from a complex, from volume-optimal cycles or from Rips representatives), `flatten(simplices, scale = 'value')` (a complex from `{ vertices, filtration }[]`).

### 3.4 Data

- **Point cloud** `{ coords: Float64Array, d }`: `n · d` coordinates, row-major, finite. Plain arrays as `coords` are a `TypeError`.
- **Distance matrix** `{ distances: Float64Array }`: `n × n`, row-major; the strict lower triangle is read, no NaN, no negative entry, `Infinity` an absent edge.
- **Grid** `{ values: Float64Array, shape }`: NumPy's order, the last axis fastest; a `height × width` image is `shape: [height, width]`. 1 to 16 axes.
- **Complex** `{ vertices: Int32Array, offsets: Uint32Array, filtrations: Float64Array, scale }`: simplex `i` is `vertices[offsets[i] .. offsets[i + 1])`, ids decreasing, entering at `filtrations[i]`, in the documented order (§2, Ordering). The functions that take a complex also accept the three arrays as number arrays, with or without `scale` (`'value'` then). A cubical complex is `{ shape, cells, dims, filtrations, scale: 'value' }` in bitmap order.
- **Scale**, the quantity the values measure: `'edgeLength'`, `'radius'`, `'squaredRadius'`, `'squaredRelaxation'`, `'epsilon'`, `'growthRadius'` or `'value'` (src/types.ts). Every Čech-type complex is on `'radius'`, the ellipsoidal one included (it was on twice the radius until 0.3.0).
- **Diagram** `{ pairs: Float64Array[], scale, coeff }`: `pairs[k] = [birth, death, …]` for `H_k`, one array per dimension from 0 to the highest the call computes (empty arrays included), essential classes with `death = Infinity`.
- **Coefficient field** `coeff`: any prime from 2 to `2^31 − 1` (2,147,483,647, the largest 32-bit `int` argument of the module), default 2. The engines are exact up to that bound: a sum of two elements stays below `2^32`, a product is taken in 64 bits, an inverse comes from a table below `2^16` and from Fermat's `a^(p − 2)` above. Zigzag persistence is over Z/2 only.
- Every result is plain data — typed arrays, numbers, strings, booleans and arrays of them — so it survives `postMessage` and `structuredClone` whole. No result has methods, and nothing the caller holds owns wasm memory.

### 3.5 Errors

- A bad argument is a `TypeError` (wrong type) or a `RangeError` (out of range) whose message names the parameter as the caller wrote it (`maxEdgeLength`, `points.coords`, `coeff`, `opts`, `ops[3].value`, …).
- Input an engine refuses is a `RangeError` carrying the engine's own message (the texts of the C++ it replaced where it replaced C++, the Rust core's `invalid input: …`), passed through unchanged. The diagram distances report ot-core's errors with ot-wasm's messages (`D`, `E`, `internalP`; numbers spelled as JavaScript spells them).
- A size limit (`input too large: …`) or a failure inside an engine (a failed fit; the exact transport solver's own iteration limit) is an `Error` with the engine's message.
- A Rust panic aborts the Rust code and surfaces as a WebAssembly `RuntimeError`; the engines validate their input and do not panic on it, except where an allocation cannot be made (WASM_HONESTY.md, row "Wasserstein: size limit").
- `@topolab/tda-wasm/ladder` follows the same classes (the engine's `invalid input: …` is a `RangeError`, any other failure an `Error`); `@topolab/tda-wasm/mapper` throws `TypeError` or `RangeError` naming the option.

## 4. Functional requirements

FR-1 API stability: the exported surface (§3) is the public contract; breaking changes need a minor bump pre-1.0, a CHANGELOG entry and a migration table (docs/MIGRATION-0.3.md for 0.3).
FR-2 Correctness: the paths that replaced GUDHI's (persistence of explicit complexes and of every builder, the module's internal `getPersistentPairs`, cubical, zigzag) are pinned to oracles recorded from the build before each change (`test/no_gudhi.test.mjs`, `test/flat_api.test.mjs`, `test/engine_routing.test.mjs`) and to Python GUDHI ground truth where claimed; a deliberate difference is listed in CHANGELOG.md and checked against an independent reference (the definition, a brute force, a plain column reduction). The ports of `src/geom/` are pinned to fixtures generated from the former CGAL build (once archive/cpp:test/native/*_fixture.hpp; since 2026-10-16 `rust/tda-core/tests/fixtures/alpha_native/cgal_alpha.tsv`, `cech_dcech/cpp_oracle.txt`, `geometry_witness/witness_cgal.txt`); a fixture disagreement means the port is wrong. Exception, deliberate and stated: iterative-solver families with no CGAL predecessor are gated on an independent verifier plus external-implementation agreement instead of bit-exact pinning. The ellipsoid complex is the first such family — its primary gate is a K-function sign-change check that pins no iterative internals, backed by agreement with t-uda/ellphi (MIT) to 1.4e-13 and with the paper's own reference to within that reference's 1e-3 tolerance. The ellipsoidal Cech complex is the second, and its solver must return a TWO-SIDED certificate rather than a converged value: a feasible point bounds the minimal intersection radius above and a weight vector in the probability simplex bounds it below through convex duality (Giunti-Hill-Ye Eq. 4), so the enclosure is valid at every iterate and `solver_tolerance` is a certified relative error. Its gates are an independent primal verifier (log-sum-exp Newton, sharing no optimizer with the shipped dual solver) applied to every simplex of a real complex, the paper's own published Section 2.4 number (4.870561397481 against a stated ~4.87), Welzl minimum enclosing balls in the isotropic limit (4.3e-16 per family, 3.0e-16 over a whole complex), and bit-identical agreement with `ellipsoid_rips_edges` on the 1-skeleton. Neither external implementation is vendored; see THIRD_PARTY_LICENSES.md. The k-fold cover is pinned to `rust/tda-core/tests/fixtures/kfold/rhomboidtiling.txt` (`rust/tda-core/tests/kfold_rhomboidtiling.rs`), generated from the CGAL-backed geoo89/rhomboidtiling reference; it is additionally cross-checked at k=1 against the weighted alpha complex and at small n against an exhaustive brute force with exact in-sphere signs. The box filtration has no external oracle of any kind — the paper's repository returned 404 when checked on 2026-09-01 — so it is gated on four independent checks written here: brute-force enumeration of the vertices of the growth program's hyperplane arrangement, the alpha=0 and alpha=1 closed forms, an all-subset nerve simulator that never uses the Helly shortcut, and a direct check of Lemma 2.24 on random box families. The diagram distances are ot-core's code copied verbatim (`scripts/sync-ot-diagram.mjs --check` fails on any difference from the recorded files); `rust/ot-diagram/tests/diagram_distances.rs` checks the copy against GUDHI/POT, Hera and a brute force over partial matchings, and the bottleneck stays pinned to the CGAL-backed fixture (`test/engine_routing.test.mjs`). The Rust core's Rips and cubical diagrams equal the engine's former GUDHI paths value for value (recorded oracle) and committed GUDHI/ripser.py/CubicalRipser fixtures. Zigzag JSON GT is insert-only. Top-dimension homology is never silently dropped (issues 2 and 3, once guarded by GUDHI's `persistence_dim_max`; `test/dim_max_regression.test.mjs`).
FR-3 Memory safety: every argument is copied into the module and every result copied out; no object that owns wasm memory is returned to the caller (the experimental `prepareComplex` handle aside, released by `dispose()` or `unload()`).
FR-4 Environments: browser, worker, Node >=22 ESM (`engines`). CI tests Node 22 and 24.
FR-5 Results are plain data (§3.4). The complex handles of 0.2 are removed (0.3.0): a builder returns typed arrays, `persistence(complex)` reduces them, and an `…Persistence` function with `complex: true` returns the diagram and the complex from one call. The one exception is outside the root entry point: the experimental `prepareComplex` (`@topolab/tda-wasm/experimental`, 2026-10-15) returns a handle that owns a native snapshot until `dispose()` or `unload()`; its diagrams are plain data.
FR-6 Honest complex labelling and guarantee tags: a construction is called a nerve only if a nerve lemma applies to it, and any construction that is not the exact object must carry an explicit guarantee tag in API docs and UI. The labelled inventory, which is the contract:
- `ellipsoidRipsComplex` and `wingComplex` are **flag complexes (Rips-type), never nerves**, built from PAIRWISE intersections, which is what their source papers build and say they build. Presenting either as a nerve or as a Cech complex is a spec violation.
- Renderer geometry MUST come from the builder's own fit, never from a second estimation: `ellipsoids` returns the ellipsoids `ellipsoidRipsComplex` and `ellipsoidCechComplex` fit, and `wings` returns the normals `wingComplex` resolved (supplied ones normalised, estimated ones as estimated) plus the unit-scale wing outline. For the wing complex this is load-bearing rather than a convenience: a wing IS its normal, so a re-estimated normal is a different wing than the one whose birth the barcode carries. Feeding the returned normals back in as `normals` MUST reproduce the k-mode complex bit for bit; shipping a renderer path that estimates wing normals itself is an FR-6 violation.
- `ellipsoidCechComplex` is a **true nerve (ellipsoidal Cech)** and may be labelled one. The argument, which must be reproduced wherever the label is used: at every radius the sets are ellipsoids, hence convex; an intersection of convex sets is convex, so every subfamily intersection is empty or contractible; a cover whose finite intersections are all contractible is a good cover and the nerve lemma applies to it; the complex built is by definition that nerve, and growing the radius induces the inclusions, so the statement holds at every scale and the persistence of the filtration is the persistence of the growing union of ellipsoids. The construction is Giunti-Hill-Ye (arXiv:2606.01548) with per-simplex minimal intersection radii; it is NOT the flag complex with a relabelled tag, and the two must never be presented as the same object.
- `cechComplex` is the ordinary Euclidean Cech complex (minimum enclosing balls) and is the isotropic special case of the above; the equality is a shipped differential test, not a remark.
- The k-fold cover slice is labelled "exact (order-k Delaunay nerve)" because the Almost Nerve lemma (Edelsbrunner-Osang, SoCG 2018) makes its persistence equal to multicover persistence; sparse or surrogate multicover routes (Buchet-Dornelas-Kerber (1+eps), Alonso (1+eps)-interleaved, the Blaser-Brun-Gardaa-Salbu core filtration with its factor-3 interleaving) MUST NOT be shipped without a tag.
- `boxFiltration` is labelled **"nerve (= flag, by Helly for boxes); step-quantized filtration"**: it is built as a flag complex and IS the nerve, because a family of axis-aligned boxes that intersects pairwise shares a common point (Alvarado-Gupta-Krishnamoorthy, arXiv:2404.05859, Lemma 2.24, proved axiswise). Downgrading that to a Rips-type tag is as much a spec violation as inflating the other two, and the quantization half of the tag is not optional: filtration values are exactly the multiples of the step size `stepSize` (the paper's pi), so API docs MUST say that bar endpoints are grid values and that diagrams at different `stepSize` are not comparable.
FR-7 Mapper is a second instrument, not a filtration builder. `mapper` (`@topolab/tda-wasm/mapper`; checks and record in `src/mapper/`, the computation in the Rust core, `rust/tda-core/src/mapper`, since 2026-10-15, so it needs `load()`) returns the 1-skeleton of the nerve of a clustered pull-back cover as a `topolab.mapper.v1` record (docs/MAPPER_RECORD.md); it computes no persistence and MUST NOT be presented as one. The contract: the cover's endpoint rule is the one written above `interval_cover` (`rust/tda-core/src/mapper/mod.rs`) and in MAPPER_RECORD.md (union exactly the lens range, consecutive overlap exactly g times the interval length, g in [0, 1)); `cluster.method` names the clusterer that ran and its parameters are the caller's, with no default and no silent substitution; node ids and edge order are deterministic in the input, so two runs are byte-identical; a constant lens throws rather than draws. Correctness is gated on hand-built toys whose nerve is known by inspection (line to path, circle with height lens to one cycle, separated clusters to components, a point in an overlap joins its clusters), never on another Mapper implementation; the committed two-circles fixture (test/fixtures/mapper/, generator committed) pins the output for regression. UI copy MUST say which lens, cover and clusterer produced the graph on screen, because changing any of them changes the graph (docs/MAPPER_INSTRUMENT.md, honesty).
FR-8 Rips representatives are a cycle (homology) per finite pair with `kind: 'cycles'` (the default) and a cocycle (cohomology) per pair, essential ones included, with `kind: 'cocycles'`; each is labelled with its kind and MUST NOT be documented or UI-labelled as the other. With `representatives`, the diagram of `ripsPersistence` MUST equal its diagram without them as a multiset per dimension, every value bit. Every representative MUST pass the checks of test/fixtures/rips_representatives/check.mjs against the input (cycle or cocycle condition, support at the birth, non-trivial on its bar); the diagrams MUST equal the oracle recorded from the former vendored-Ripser build. Gates: test/rips_representatives.test.mjs, rust/tda-core/tests/rips_representatives.rs and docs/RIPS_REPRESENTATIVES.md; honesty inventory in WASM_HONESTY.md.
FR-9 Volume-optimal cycles are the Obayashi 2018 §5 merge-tree path for (n-1)-homology on convex triangulations in R^n only. `volumeOptimalCycles` MUST NOT claim general-q volume-optimal cycles or HomCloud parity. HomCloud remains an external oracle for fixtures only and MUST NOT enter the tree. Gates: test/volume_optimal.test.mjs, test/witness_voc.test.mjs, rust/tda-core/src/voc/tests.rs, test/volume_optimal_oracle.test.mjs (the C++ tests archive/cpp:test/native/test_volume_optimal.cpp and archive/cpp:test/native/test_volume_optimal_fast.cpp are on the branch `archive/cpp`), docs/VOLUME_OPTIMAL_CYCLE.md.


## 5. Non-functional requirements

NFR-1 MIT. Every statically linked dependency must stay permissive; adding a GPL or LGPL dependency to the WASM build is a spec violation, not an implementation detail. Verify with `grep -ri cgal src/` and by checking THIRD_PARTY_LICENSES.md against what scripts/build_ph.sh actually compiles.
NFR-2 Release wasm: assertions off, SIMD + wasm-exceptions on.
NFR-3 Strict TypeScript stays enabled.
NFR-4 Once published, the package must be consumable without building (`dist/` ships prebuilt).
NFR-5 A benchmark number is published only with its machine, build, date and input (benchmarks/), and a speed claim names its case.

NFR-7 No GUDHI and no Boost in the WASM module: neither is linked or included, and no GUDHI code is transcribed except the farthest-point sampling of `rust/tda-core/src/geometry/sampling.rs`, an edited port of `choose_n_farthest_points` that carries GUDHI's MIT notice. The module is Rust only since 2026-10-16 (until then `scripts/build_ph.sh` listed every header the preprocessor reached and stopped on any under `gudhi/` or `boost/`); `test/package_smoke.test.mjs` checks the packed module and sources. GUDHI (Python and C++ headers) stays a development-time oracle in tests and fixture generators only.

NFR-6 The simplex ORDER is part of the API (§2, Ordering; since 0.3.0 for every builder); the simplex SET is reproducible call to call only for input in general position and for the builders with their own insertion order (the k-fold cover, the Delaunay–Čech complex). Consumers that need the same complex on degenerate input must not rely on the alpha builder returning it twice.

NFR-8 No global state: the package writes nothing to `globalThis` (`load()` included), and loading from bytes or a compiled module reads none of `Request`, `Response` and `fetch` (0.3.0).

NFR-9 The diagram distances are the code of `@topolab/ot-wasm`: `rust/ot-diagram` holds ot-core's files verbatim, recorded in `rust/ot-diagram/UPSTREAM.json`, and `npm test` and CI fail when a copy differs. A newer ot-core is taken with `scripts/sync-ot-diagram.mjs --from`, never by editing a copy.

## 6. Verification

V-1 test + typecheck + `cargo test --workspace` (the recorded C++ oracles); no C or C++ (`scripts/check_no_cpp.sh`). `"private": true` stays in package.json until the maintainers publish.
V-2 CI tests Node 22 and 24. Do not claim another Node version until CI runs it.
V-3 Pack audit before a real public release.
V-4 Publish to npm from CI with provenance.

## 7. Proposed updates (ranked)

1. Publication: the npm package. The README's install line is written for it and does not work until it is published.
2. Done 2026-10-11: the 0.3 API (docs/MIGRATION-0.3.md). It has no handles: every result is plain data (FR-5).
3. Done 2026-10-05: Wasserstein is exact (Hera removed); routed timings in CHANGELOG.md. Done 2026-10-11: the diagram distances are ot-core's code (NFR-9) and the greedy approximation is removed.
4. Done 2026-10-10: CONTRIBUTING.md and SECURITY.md.

## 8. Out of scope

- Exact-predicate builds beyond the triangulations' predicates (the filtration values stay double precision).
- The strong witness complex; only the weak variant is implemented.
- The full (r, k) multicover bifiltration and the half-integer (slab) slices: the engine is one-parameter and only the fixed-k slice is implemented.
- Weighted multicover slices: the level-by-level construction is proven for unweighted points only (arXiv:2011.03617, Theorem 5); `kFoldCoverComplex` takes no weights.
- The k-fold cover outside 3D, or on input of lower affine rank.
- The coupled alpha complex outside the plane, with weights or more than two colours, and the paper's scalable lifted-Delaunay algorithm. The builder takes unweighted planar points in colours 0 and 1, at most 24 of them, up to simplex dimension 3, and throws on more points, another colour or a higher cap.
- An approximate (greedy, auction) Wasserstein distance: `diagramWasserstein` is exact, and the greedy methods were removed in 0.3.0.
- Claiming a GUDHI port, or GUDHI parity beyond the pinned oracles.
- The ellipsoid complex above ambient dimension 3: 2D and 3D only, and higher dimensions throw rather than degrade.
- The ellipsoidal Cech complex above ambient dimension 3, and families of more than 16 ellipsoids in one simplex (`maxSimplexDim` <= 15). Both throw rather than degrade.
- 3D wing complexes (open research; this tree implements the paper's 2D scope only).
- Calling the wing complex a nerve: it is the flag complex of pairwise wing intersection.
- The box filtration's pixel cover, box mapper, k-optimal expansion and eps-enlarged variant: only the point cover is implemented, in 2D and 3D.
- Shipping or vendoring an LP solver for the box filtration. The paper's growth program does not separate per coordinate, but its objective is L-natural-convex and is solved exactly in closed form; introducing a solver dependency for it is a spec violation under NFR-1 unless cleared first.
- Treating the box filtration's step quantization as noise, or comparing box diagrams computed at different `stepSize`.
- Mapper beyond the shipped scope: a 2D (rectangle-grid) cover, simplices above dimension 1, multiscale or ball Mapper, Reeb-graph identification, PCA or density lenses inside the engine (pass any channel as `user`), KeplerMapper or tda-mapper parameter parity, and a second clusterer until it is named in `cluster.method` and shipped with its own toys.

Collinear alpha triangulation MUST preserve the exact lower hull at all
finite input scales; intermediate overflow or underflow MUST NOT hide sites.

### Exact k-fold level geometry (2026-10-17)

The k-fold builder translates only when all coordinate differences are exact.
Order-j lifted sites are exact `(sum p, j sum |p|^2)` expansion rows; positive
affine scaling relates these to the subset centroids and their lifted heights.
Predicate filters include the sums' errors; uncertain signs use exact
expansions, with Morton-priority height perturbation on exact ties. This fixes
issue #77 without changing the filtration-value contract (relative 2^-44).

K-fold cover filtration retains finite cell radii above the historical bounding-box threshold. Eventual contractibility of the cover does not justify changing those values to Infinity.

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

The main and ladder modules declare 4 GiB (65,536 pages). A host may refuse
growth earlier. On a recorded allocator refusal whose request still fits the
remaining declared address space, `limitBytes` reports reached memory and
`declaredMaxBytes` retains the module maximum. Fit estimates use reached pages.
The message names both limits; a subsequent small call works in a live host.
Reached pages are an observed retry budget, not a permanent device ceiling.
Layout overflow and JavaScript result-copy failures do not establish a lower
WebAssembly limit. The wasm32 single-allocation ceiling remains 2,147,483,647
bytes. iOS 27.1 Simulator Safari reached 2,581,528,576 bytes in the million-point
alpha refusal test; physical iOS devices are not measured.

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
[FIT_ESTIMATES.md](docs/FIT_ESTIMATES.md) for the per-export laws and omissions.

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
