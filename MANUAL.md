# @topolab/tda

topolab TDA: topological data analysis for the browser and Node.js, in Rust
compiled to WebAssembly. Build a complex from points or from an image (Rips,
alpha, Čech, Delaunay–Čech, cubical and others), compute its persistent
homology, and compare or summarise the diagrams (Betti numbers and curves,
landscapes, images, bottleneck and Wasserstein distances). Everything runs on
the caller's machine, with no runtime dependency and nothing native to install.

The complexes, persistence computations and diagram functions of the Features
table are Rust (`rust/`: every builder, the regular
triangulations and exact predicates, the persistence engines, the diagram
distances of `@topolab/ot` and the representations) in
one module built with wasm-bindgen, and commutative ladders in a second
module.

## Features

| Feature | Status | Backend | Notes |
|---------|--------|---------|-------|
| **Alpha complex** | Stable | Rust (`rust/tda-core/src/alpha`, on the Rust triangulation) | `alphaComplex`, `alphaPersistence`: points in 3D, unweighted or weighted (the `weights` option, squared radii), over an exact regular (weighted Delaunay) triangulation. Simplices in the documented order |
| **Persistent homology** | Stable | Rust core | `persistence(complex, { coeff })` of any explicit complex given as typed arrays (closed and monotone, checked and put in the documented order by the Rust core; no simplex tree), and each builder's `…Persistence` function, reduced by the Rust core's (co)homology reducer with clearing: GUDHI's diagram, every value bit. Coefficient fields `Z/p` for every prime `p` up to 2^31 − 1 |
| **Cubical complex** | Stable | Rust core | `cubicalComplex`, `cubicalPersistence` of an image or volume `{ values, shape }` in NumPy's axis order, up to 16 axes. Cells with GUDHI's bitmap numbering, values and order, as typed arrays, without building a bitmap (a cell whose smallest top cells carry both -0 and +0 is at -0). Persistence of 2D and 3D grids (T-construction) by the Rust core (union-find with Alexander duality, H1 of volumes over Z/p), other dimensions by the reducer on the Rust core's cells. Same diagrams as GUDHI's bitmap |
| **Vertex cubical persistence** | Experimental | Rust core | `cubicalPersistence(image, { construction: 'V' })`: 2D V-construction (values on vertices, lower star), H0 and H1 by union-find on the primal grid and its planar dual. No 3D |
| **Zigzag persistence** | Stable | Rust core | `zigzagPersistence(ops)` with `insertOp` and `removeOp`: bars on operation indices, and on the operations' values when every operation has one. One engine, the FastZigzag conversion ([13](https://topolab.ai/tda/docs/references/#dey-and-hou-2022)): the zigzag becomes one ordinary filtration of a cone complex, reduced over Z/2 by the Rust core's persistent cohomology. Input that is not a zigzag of cell complexes (a face missing, a cell inserted twice, a face removed before its coface; values that are not monotone or are NaN) is refused with a `RangeError` naming the operation. Pinned bar for bar against barcodes recorded from GUDHI's `Zigzag_persistence`, and against Dionysus 2 on 24 sequences with true removals and reinsertions. |
| **Persistence vineyards** | Stable | Rust core (`rust/tda-core/src/vineyard`) | `vineyard(complex, frames)`: every class of the diagram followed through a straight-line homotopy of the values on one complex over `Z/coeff` ([9](https://topolab.ai/tda/docs/references/#cohen-steiner-edelsbrunner-and-morozov-2006)). The decomposition D = RU of the boundary matrix is computed once and repaired in linear time at each transposition of two simplices adjacent in the filtration order, every case of the paper; the vines come back as their breakpoints (time, birth, death and the simplices that carry the class), and `representatives: { times, dims? }` extracts representative cycles at chosen times. Checked against GUDHI 3.12 on 30 seeded simplicial, cubical and Rips homotopies over Z/2 and Z/3 at frames and interpolated times, and against the from-scratch reducer after every transposition in the Rust tests. `cubicalVineyard(images)`: the same for a sequence of images or volumes of one shape (the T-construction complex, cells as bitmap positions). `ripsVineyard(clouds)`: for moving points, on one flag complex valued by each cloud's longest edges, exact below `maxEdgeLength` |
| **Čech complex** | Stable | Rust (`rust/tda-core/src/geometry`, `rust/tda-core/src/alpha`) | `cechComplex`: the full Čech complex in any dimension, radii from minimal enclosing balls ([38](https://topolab.ai/tda/docs/references/#welzl-1991)). `cechPersistence` computes, for points in dimension 1 to 3, on the **Delaunay–Čech complex** (`delaunayCechComplex`): the same diagram in homology dimensions below `maxSimplexDim` ([4](https://topolab.ai/tda/docs/references/#bauer-and-edelsbrunner-2017)) (bit for bit against the full complex in general position, within a few ulps where the input's ties are not exact in double precision). Above dimension 3 it computes on the full complex. |
| **Ellipsoid complex (Rips-type)** | Experimental | Rust (`rust/tda-core/src/ellipsoid`) | `ripsTypeEllipsoidComplex`, `ripsTypeEllipsoidPersistence`, `ellipsoids`: a **flag complex** (Rips-type), not a nerve, which is what the source paper builds and says it builds. Anisotropic ellipsoids from local PCA ([7](https://topolab.ai/tda/docs/references/#canova-et-al)). 2D and 3D only. Values on the edge-length scale. The nerve over the same ellipsoids is the next row |
| **Ellipsoidal Čech complex** | Experimental | Rust (`rust/tda-core/src/ellipsoid`) | `ellipsoidalCechComplex`, `ellipsoidalCechPersistence`: a **true nerve** (ellipsoidal Čech). Ellipsoids are convex, so every subfamily intersection is convex, the cover is good at every radius and the nerve lemma applies: this complex is homotopy equivalent to the union of the growing ellipsoids at every scale. Per-simplex minimal intersection radius ([22](https://topolab.ai/tda/docs/references/#giunti-hill-and-ye)). Same ellipsoids as the row above; 2D and 3D only. Values on the radius scale (half the Rips-type values), cutoff `maxRadius` |
| **Wing complex** | Experimental | `rust/tda-core/src/wing` | `wingComplex`, `wingPersistence`, `wings`: a 2D **flag complex (Rips-type)**, never a nerve. Edge entry values are computed analytically [39](https://topolab.ai/tda/docs/references/#weng-and-zhao-2026). `wings` returns the wings themselves, including the normals the builder estimated, so a renderer never re-estimates them. 3D is open research and is not implemented |
| **Box filtration** | Experimental | Rust (`rust/tda-core/src/boxes.rs`) | `boxFiltration`, `boxFiltrationPersistence`: the 2D/3D **nerve (= flag, by Helly for boxes)** of a cover by grown axis-aligned boxes; step-quantized filtration. Bar endpoints are multiples of the chosen step size [2](https://topolab.ai/tda/docs/references/#alvarado-gupta-and-krishnamoorthy). No LP solver: the paper's expansion program is solved by exact steepest descent with a closed-form line search |
| **order-k Delaunay mosaic** | Stable | Rust (`rust/tda-core/src/kfold`, on the Rust triangulation and predicates) | `orderKDelaunayMosaic`, `orderKDelaunayMosaicPersistence`: **exact (order-k Delaunay nerve).** The order-k Delaunay mosaic filtered by the squared radius function; its persistence equals the multicover persistence of `{x : \|B(x,r) ∩ X\| ≥ k}` exactly (the "Almost Nerve" lemma ([16](https://topolab.ai/tda/docs/references/#edelsbrunner-and-osang-2018))), so no approximation tag applies. 3D, unweighted points only; coincident and exactly cospherical input (unjittered lattices from k = 2 on) is refused, not degraded. Input cospherical only to within double precision (the Explorer's 100-point sphere at k ≥ 4) is answered by an exact O(n⁵) fallback, at most 128 points, reported as `diagnostics.usedExactFallback` |
| **Chromatic and coupled alpha (2D and 3D)** | Experimental | Rust (`rust/tda-core/src/chromatic_alpha`) | Squared-radius complexes, colour restrictions and nested layers. See [Chromatic alpha complexes](docs/CHROMATIC_ALPHA.md). |
| **Euclidean witness complex** | Experimental | Rust (`rust/tda-core/src/geometry`) | `witnessComplex`: the *weak* (relaxed) witness complex only ([11](https://topolab.ai/tda/docs/references/#de-silva-and-carlsson-2004)), relaxed as in ([6](https://topolab.ai/tda/docs/references/#boissonnat-guibas-and-oudot-2009)): GUDHI `Euclidean_witness_complex` semantics, the same complex wherever the landmarks agree; the strong variant is not implemented. Landmarks by deterministic farthest-point sampling (fixed starting index, an exact tie to the smallest index), not random |
| **Bottleneck distance** | Stable | Rust (`topolab_tda::distances`) | `diagramBottleneck(D, E)`: the exact bottleneck distance between the pairs of one homology dimension, with an optimal matching (augmenting paths over a k-d tree). The same values and messages as `@topolab/ot` |
| **Rips complex** | Experimental | Rust core | `ripsComplex(points or { distances }, { maxEdgeLength, maxSimplexDim })` builds the complex in the Rust core by clique enumeration over a sorted neighbour graph (no simplex tree): GUDHI's `Rips_complex` simplices, every value bit, as typed arrays. `ripsPersistence(points or { distances }, { maxDim, maxEdgeLength, coeff })` computes the diagram directly, without the complex, with GUDHI's values; with the `representatives` option it also returns a representative of every pair: a **cycle** (homology, finite pairs) or a **cocycle** (cohomology, every pair). See `docs/RIPS_REPRESENTATIVES.md` |
| **Wasserstein distance** | Stable | Rust (`topolab_tda::distances`) | `diagramWasserstein(D, E, { order, internalP })`: the **exact** q-Wasserstein distance (network simplex on the diagonal-augmented transport problem, `L_internalP` ground metric, `L∞` by default) between the pairs of one homology dimension, with the matching. No greedy fallback and no limit on transport arcs |
| **Betti numbers and curves** | Experimental | Rust core | `bettiNumbers(diagram, t)`, `bettiCurve(diagram, grid)`: count the intervals containing each query value |
| **Persistence landscapes** | Experimental | Rust core | `persistenceLandscape(pairs, { grid, layers })`: the landscapes λ₁ … λ_layers sampled at the points you give (not the exact piecewise-linear functions): each pair's tent laid on its run of the sorted points, the k largest kept per point for every level in one pass (selected in one sweep above k = 16). The values of the definition, bit for bit |
| **Persistence images** | Experimental | Rust core | `persistenceImage(pairs, { resolution, bounds, sigma, weightPower })`: Gaussian kernels of the pairs on a `[rows, columns]` grid of (persistence, birth) pixels, each pixel's terms added in the input order of the pairs |
| **Rips representatives** | Experimental | Rust core | `ripsPersistence(points, { representatives })`: `{ kind: 'cycles' }` (default) gives drawable homology cycles for the finite pairs; `{ kind: 'cocycles' }` cohomology cocycles for every pair, as ripser.py's `do_cocycles`. Every representative is checked against the input in `test/rips_representatives.test.mjs`. Not shortest cycles. See `docs/RIPS_REPRESENTATIVES.md` |
| **Volume-optimal cycles** | Experimental | Rust core | `volumeOptimalCycles(complex, { dim, pair })`: the merge-tree method ([35](https://topolab.ai/tda/docs/references/#obayashi-2018), §5), for **(n−1)-homology** on convex triangulations in Rⁿ only. Not general-q volume-optimal cycles; not HomCloud parity. See `docs/VOLUME_OPTIMAL_CYCLE.md` |
| **Commutative ladders** | Experimental | Rust → wasm (`topolab_tda::ladder`, `@topolab/tda/ladder`) | From a ladder filtration (each simplex's entry column in the lower and upper row of CL(n)), over GF(p): the **exact** decomposition of `H_q` on CL(n), n ≤ 4, into indecomposables (on CL(4) its 76: 55 intervals, N1…N21; CL(1)–CL(3) by extension by zero, reported on CL(n)), and on CL(n) the source-sink interval approximation and **connected persistence diagram** as a `topolab.cpd.v2` record ([26](https://topolab.ai/tda/docs/references/#hiraoka-nakashima-obayashi-and-xu-2023)). Computed by zigzag persistence of subcomplexes only (FastZigzag over GF(p)). Equi-oriented ladders and the ξss assignment only. A WebAssembly module of its own. See `docs/LADDER.md` |
| **Two-parameter persistence** | Experimental | Rust (`rust/tda-core/src/two_parameter`) | Over Z/2. `functionRipsPresentation`, `degreeRipsPresentation`, `bifiltrationPresentation`: the minimal presentation of the homology of a function-Rips or degree-Rips bifiltration or of any bifiltered complex, one grade a cell or several; `bigradedBetti`: the bigraded Betti numbers and the Hilbert function; `barcode`: the barcode along lines of non-negative slope; `coarsenPresentation`: the module coarsened onto RIVET's grid of bins; `parseRivetInput`, `rivetPresentation`, `firepPresentation`: RIVET's input files (point clouds, metric spaces, bifiltrations, FIReps) and their modules. `augmentedArrangement` (`@topolab/tda/experimental`): RIVET's augmented arrangement, which answers barcodes along lines from a stored template per cell; its barcodes match RIVET's on the lines of `benchmarks/two_parameter/rivet_fibered.py`. |
| **Prepared complexes** | Experimental | Rust core (`src/prepared.ts`, `@topolab/tda/experimental`) | `prepareComplex(complex)` validates, copies and orders a complex and finds its facets once; the handle's `persistence({ coeff, minPersistence })` then runs only the reduction, with the same arrays as `persistence(complex, opts)`. Its handle owns native memory, as does `augmentedArrangement`'s: call `dispose()` (or `unload()`). May change or go away in any release. |

## Stability

The Status column of the Features table gives each feature one of two labels.

- **Stable**: the function is documented in the API Reference, tested against
  the independent references named in
  [`docs/NUMERICAL_CONTRACTS.md`](docs/NUMERICAL_CONTRACTS.md) (that file says
  what each comparison covers and what it does not), and kept. Where a change
  alters the output of a stable function, `CHANGELOG.md` says so.
- **Experimental**: the function works and is tested, but it promises less. Its
  options, defaults or result shape can change in any release, it can be
  removed, and its numerical contract row says how far its values are
  checked (several are not claimed to match a reference bit for bit). Using it
  is a choice: read its row in the table and its section below first.

The label is attached to the feature, not to the entry point. Most
experimental functions are exported from the root next to the stable ones.
`@topolab/tda/ladder` is experimental as a whole. `@topolab/tda/experimental` holds the APIs that may change or go
away in any release and that leave the plain-data contract of the root:
`prepareComplex` and `augmentedArrangement`, whose handles own memory inside
WebAssembly.

The version is in `package.json`. A 0.x version promises no compatibility
under semantic versioning; every change that affects a caller is listed in
`CHANGELOG.md`.
Fields of a `TOO_LARGE` error that are marked as diagnostics in the type
(`functionId`, `phaseId`, `recoveryMilliseconds`, `inUseBytes`) are not part of
the stable API.

## Installation

```bash
npm install @topolab/tda@0.6.0
```

The package is ES-module only and has no runtime dependencies. It needs
Node.js 22 or later, or a browser with WebAssembly SIMD, bulk memory and
reference types (see [Requirements](#requirements)). The WebAssembly module,
`dist/tda.wasm`, about 2.3 MB (about 0.9 MB gzipped), is part of the package;
see [WASM module size](#wasm-module-size).

The package exports `@topolab/tda`, `@topolab/tda/ladder`,
`@topolab/tda/experimental` (APIs that may
change in any release, see [Stability](#stability)), the two WebAssembly
binaries `@topolab/tda/tda.wasm` and `@topolab/tda/ladder.wasm` (for
`load(source)`), and `@topolab/tda/package.json`; no other file of
`dist/` is exported. To build the package from its source repository instead,
see [Building from source](#building-from-source).

### Requirements

| | Needs | Tested |
|---|---|---|
| Node.js | 22 or later | 22 and 24 |
| Browsers | WebAssembly SIMD, bulk memory and reference types: Chrome 96, Firefox 89, Safari 16.4 or later by the feature list (SIMD sets Firefox and Safari, reference types Chrome) | current Chrome, Edge, Firefox and WebKit (Playwright), macOS Safari and Safari in the iOS 27.1 Simulator, direct and bundled by Vite, esbuild and webpack |
| Operating systems | none beyond the above | macOS (arm64) and a Linux container; **not** Windows, native Linux x86-64, Android or a physical iPhone or iPad |

The minimum browser versions come from the WebAssembly features the module
uses, not from running those versions. Every test ran on one Apple M2 Ultra:
[`docs/NUMERICAL_CONTRACTS.md`](docs/NUMERICAL_CONTRACTS.md#platforms-the-contracts-were-tested-on)
lists what was and was not tested. Rosetta for Linux (Docker Desktop's linux/amd64 containers on
Apple silicon) mis-executes two x86-64 patterns V8 emits for f64x2 lane reads;
the module avoids both (`npm run test:rosetta` checks it in such a
container). Memory: the module declares a 4 GiB maximum, which a browser or
device may not supply; see [Errors](#errors) and [Memory](#memory).

### Content Security Policy

The module's glue (wasm-bindgen) contains no `eval` and no `Function(`
constructor, so no JavaScript `unsafe-eval` is needed. Compiling WebAssembly
needs `wasm-unsafe-eval` in `script-src`. Allow the worker and asset origins
used by your application.

### Loading the WebAssembly module

Call `await load()` once per thread before the functions that need the module;
until it resolves they throw `Error('@topolab/tda is not loaded: await
load() first')`. `load()` without an argument reads the binary next to the
package's code, `new URL('./tda.wasm', import.meta.url)`:

- **Node** reads the file with `fs`.
- **A bundler** that understands `new URL(…, import.meta.url)` emits
  `tda.wasm` as an asset and rewrites the URL; the browser then fetches it.
  Vite 8 and webpack 5 do (tested, `npm run test:browser`). esbuild does not:
  it leaves the expression as it is, and `import.meta.url` is then the
  bundle's own URL, so copy the package's `dist/tda.wasm` next to the bundle
  (and, if you use `./ladder`, its `dist/ladder/tda_ladder_bg.wasm` into a
  `ladder` folder there), or pass `load` a URL.
  Without the file, `load()` rejects with `fetching the WebAssembly module
  failed: 404` and nothing is loaded.
- **Otherwise** serve `@topolab/tda/tda.wasm` yourself and pass its URL,
  or pass the bytes, a `Response` (or a promise of one) or a compiled
  `WebAssembly.Module`: `await load('/assets/tda.wasm')`,
  `await load(fetch(url))`, `await load(bytes)`.

`load` writes nothing to `globalThis`. Once the module is loaded, calling it
again returns the same promise and ignores the argument. While a load is in
progress, a call with the same argument (or none both times) shares it and its
outcome; a call with another argument waits for it, resolves when it succeeds,
and when it fails loads from its own argument instead of sharing the failure.
A failed load is not kept, so a later call can retry. `unload()` rejects every
load in progress and drops the module so
that its memory (which wasm never shrinks) can be reclaimed; results already
returned stay valid. `isLoaded()` says whether a load has resolved, and
`version()` is the version the module was built as (the package's).

`@topolab/tda/ladder` has its own `load`, `unload`, `isLoaded` and
`version`, and reads `ladder.wasm` the same way
(`@topolab/tda/ladder.wasm`). In a Web Worker, load once in the worker and
post results back: they are plain data (see [Data](#data)).

## Quick start

Save as `quickstart.mjs` in a project that has the package installed and run
`node quickstart.mjs`.

```js
import { load, pointCloud, ripsPersistence } from '@topolab/tda';

await load(); // once, before the first call

// The corners of a unit square. The four components merge as the edges
// appear at distance 1; the loop they close is created then and is filled at
// the diagonal, 2^(1/2).
const points = pointCloud([[0, 0], [1, 0], [1, 1], [0, 1]]);
const diagram = ripsPersistence(points, { maxDim: 1 });

console.log(diagram.scale);                // 'edgeLength'
console.log(Array.from(diagram.pairs[0])); // [0, 1, 0, 1, 0, 1, 0, Infinity]
console.log(Array.from(diagram.pairs[1])); // [1, 1.4142135623730951]
```

`pairs[k]` is a flat array `[birth, death, birth, death, …]` for the
homology of dimension `k`. A death of `Infinity` means the class still
persists at the end of the computed filtration. With a finite cutoff, it may
be destroyed at a larger scale. The comment after each `console.log` is the value
it prints, written as JavaScript. `test/readme_examples.test.mjs` runs this example, and every other
`js` example of this manual, as written and compares what it prints with those
comments.

### Which function do I call?

| You have | Call | Notes |
|---|---|---|
| points, and want the Rips diagram | `ripsPersistence` | `maxDim`, `maxEdgeLength`, `coeff` |
| points in 3D (a planar cloud with z = 0), and want the alpha diagram | `alphaPersistence` | unweighted or weighted |
| points, and want the **Čech** diagram | **`cechPersistence`** | one call; pass `maxRadius`. For points in dimension 1 to 3 it works on the Delaunay–Čech complex, whose diagram agrees with the full Čech diagram below `maxSimplexDim`. Do not build `cechComplex` and pass it to `persistence` for a diagram: `cechComplex` is the full Čech complex and grows combinatorially |
| an image or a volume | `cubicalPersistence` | `{ values, shape }`, NumPy axis order |
| a complex you built or got from a `…Complex` function | `persistence` | |
| one complex with time-varying values (a time series), and want to follow each class | `vineyard` | `coeff` (default 2); values at time 0 and one array per later frame |
| images or volumes of the same shape over time, and want to follow each class | `cubicalVineyard` | `coeff` (default 2); one `{ values, shape }` per frame |
| moving points (the same points at several times), and want to follow each Rips class | `ripsVineyard` | `coeff` (default 2); one point cloud per frame; `maxDim`, `maxEdgeLength` |
| two diagrams | `diagramBottleneck`, `diagramWasserstein` | exact, with the matching |
| a diagram, and a vector for a model | `bettiCurve`, `persistenceLandscape`, `persistenceImage` | |

### A complex, step by step

The same in steps, with an alpha complex: build the complex, reduce it, read
the Betti numbers at one value. A `{ vertices, offsets, filtrations, scale }`
complex is plain data you can inspect, store or pass on.

```js
import { load, pointCloud, alphaComplex, persistence, alphaPersistence, bettiNumbers } from '@topolab/tda';

await load();

// The four vertices of a regular tetrahedron with edges of length 2 sqrt(2).
const points = pointCloud([
  [1, 1, 1],
  [1, -1, -1],
  [-1, 1, -1],
  [-1, -1, 1]
]);

const complex = alphaComplex(points);           // { vertices, offsets, filtrations, scale }
console.log(complex.filtrations.length);        // 15
console.log(complex.scale);                     // 'squaredRadius'

const diagram = persistence(complex);           // { pairs, scale, coeff }
console.log(diagram.pairs.map((p) => p.length / 2)); // [4, 3, 1, 0]
// H2: the four triangles close a cavity at squared radius 8/3, the solid fills it at 3.
console.log(Array.from(diagram.pairs[2]));      // [2.6666666666666665, 3]
console.log(Array.from(bettiNumbers(diagram, 2.8))); // [1, 0, 1, 0]

// The same diagram in one call; the complex stays in WebAssembly.
console.log(Array.from(alphaPersistence(points).pairs[2])); // [2.6666666666666665, 3]
```

A typed array in a comment is written as an array, and several printed
arguments are separated by commas.

## Data

The functions take and return plain data: typed arrays, numbers, strings,
booleans, and arrays and objects of them. A variant of a computation is an
option, not another function.

### Point clouds and distance matrices

A point cloud is `{ coords: Float64Array, d }`: `n` points of `d`
coordinates, row-major (`coords[i·d + c]`). `pointCloud(rows)` converts nested
arrays; `{ coords: Float64Array.from(flat), d }` converts a flat array. A plain
array as `coords` is a `TypeError`, not converted. The Rips functions also take
a distance matrix `{ distances: Float64Array }`, `n × n` row-major, of which
only the strict lower triangle is read (`Infinity` is an absent edge; entries
must be non-negative and not NaN). Options such as `weights`, `normals`,
`grid` and the pairs given to the diagram functions are a `Float64Array` or an
array of numbers (converted).

```js
import { load, pointCloud, ripsPersistence } from '@topolab/tda';

await load();

const rows = [[0, 0], [1, 0], [0, 1], [1, 1]];
const a = pointCloud(rows);                                   // { coords: Float64Array(8), d: 2 }
const b = { coords: Float64Array.from(rows.flat()), d: 2 };   // the same cloud from a flat array
const n = rows.length;
const distances = new Float64Array(n * n);
for (let i = 0; i < n; i++) {
  for (let j = 0; j < n; j++) {
    const dx = rows[i][0] - rows[j][0];
    const dy = rows[i][1] - rows[j][1];
    distances[i * n + j] = Math.sqrt(dx * dx + dy * dy); // correctly rounded in every engine; Math.hypot need not be
  }
}

console.log(Array.from(ripsPersistence(a).pairs[1]));             // [1, 1.4142135623730951]
console.log(Array.from(ripsPersistence(b).pairs[1]));             // [1, 1.4142135623730951]
console.log(Array.from(ripsPersistence({ distances }).pairs[1])); // [1, 1.4142135623730951]

// Every result survives structuredClone and postMessage whole.
const copy = structuredClone(ripsPersistence(a));
console.log(copy.pairs[1] instanceof Float64Array, copy.scale, copy.coeff); // true, 'edgeLength', 2
```

### Images and volumes

An image or volume is `{ values: Float64Array, shape }` in NumPy's order: the
last axis varies fastest, so a `height × width` image is
`shape: [height, width]`, its pixel `(row, column)` at
`values[row · width + column]`, and a volume is `[depth, height, width]`. Up
to 16 axes.

> **A reversed shape on a non-square image runs and gives a wrong diagram.**
> It does not transpose the picture: it reads the flat array with the wrong
> stride. Only a square grid is safe from it, which is why such a mistake can
> pass tests on square images.

```js
import { load, cubicalPersistence } from '@topolab/tda';

await load();

// 3 rows, 5 columns: a frame at 0 around two pixels at 9.
const values = Float64Array.of(
  0, 0, 0, 0, 0,
  0, 9, 0, 9, 0,
  0, 0, 0, 0, 0
);
console.log(Array.from(cubicalPersistence({ values, shape: [3, 5] }).pairs[1])); // [0, 9, 0, 9]
// The same values with the shape reversed: no error, and no H1 at all.
console.log(Array.from(cubicalPersistence({ values, shape: [5, 3] }).pairs[1])); // []
```

From a canvas, take one channel of the `ImageData` (whose pixels are in the
same order, four bytes each):

```ts
const { data, width, height } = ctx.getImageData(0, 0, canvas.width, canvas.height);
const values = Float64Array.from({ length: width * height }, (_, i) => data[4 * i]); // red
const diagram = cubicalPersistence({ values, shape: [height, width] });
```

### Complexes

A filtered simplicial complex is three typed arrays (CSR) and its scale:

```ts
interface Complex {
  vertices: Int32Array;      // the vertex ids of every simplex, concatenated, increasing within a simplex
  offsets: Uint32Array;      // length count + 1: simplex i is vertices[offsets[i] .. offsets[i + 1])
  filtrations: Float64Array; // the value at which simplex i enters
  scale: Scale;              // the quantity the values measure (below)
}
```

Every simplex lists its vertex ids in increasing order, as GUDHI's Python
interface and Dionysus list them, and every builder lists its
simplices in one documented order: by value (-0 equal to +0), then by
dimension, then lexicographically on the increasing vertex lists (the order
Python's `sorted` gives the lists). Values never decrease and every face comes
before its cofaces. (Where the input's ties are not exact in double
precision, the full Čech complex raises a coface to its faces' values; see
`cechComplex` below.)

Every function that takes simplices accepts each simplex's vertices in any
order and sorts them; a vertex listed twice in one simplex is a `RangeError`.
That holds for a complex (`persistence`, `volumeOptimalCycles`), for
`flatten`, which returns the lists sorted, and for the ladder filtrations
(`@topolab/tda/ladder`); zigzag operations name their faces by cell id,
in any order. Every simplex the package returns (complexes, Rips
representatives, volume-optimal cycles and their boundaries) lists its
vertices in increasing order; a Rips representative's coefficients orient
each simplex by that order.

The functions that take a complex (`persistence`, `volumeOptimalCycles`,
`materialize`) also accept the three arrays as arrays of numbers, with or
without `scale` (`'value'` when absent). `persistence` takes a complex in
which every face of every simplex is listed (its vertices included), no face
has a larger value than a coface, no simplex is listed twice or lists a vertex
twice, and no value is NaN; anything else is a `RangeError` naming the
simplex. Simplex order does not matter. An empty complex has an empty
diagram.

`materialize(complex)` gives the `{ vertices, filtration }[]` list, only when
you need objects; `flatten(simplices, scale?)` turns such a list back into a
complex. Some builders return extras beside the arrays: the order-k mosaic
returns its `mosaicVertices` and `diagnostics`. The box filtration returns its grid
(`numSteps`, `stepSize`, `weight`, `maxBirthStep`, `numEdges`), `diagnostics`
and, on request, the grown `boxes`. A cubical complex is
`{ shape, cells, dims, filtrations, scale: 'value' }`, each cell by its
position in the bitmap of `2 · shape[i] + 1` positions along axis `i`, in the
order (value, cell dimension, bitmap position).

### Diagrams

A diagram is `{ pairs, scale, coeff }`. `pairs[k]` lists the classes of
Hₖ as `[birth, death, birth, death, …]` in a `Float64Array`, essential
classes with `death = Infinity`, one array per dimension from 0 to the highest
the call computes (empty arrays included): the complex's top dimension for
`persistence`, `maxDim` for `ripsPersistence`, `maxSimplexDim` for a builder's
`…Persistence` function (3 for `alphaPersistence`), the number of axes for
`cubicalPersistence`. Pairs with `birth = death` are not listed, nor, with
the `minPersistence` option, the finite pairs with `death − birth <=
minPersistence` (below). `coeff` is the field the diagram was computed over.

Within a dimension, `persistence` and the builders' `…Persistence` functions
list the finite pairs in the order of their death simplex, then the essential
classes in the order of their birth simplex, an order that depends on the
complex only; `ripsPersistence` and `cubicalPersistence` list them in their
engine's order. The functions that read one dimension
(`persistenceLandscape`, `persistenceImage`, `diagramWasserstein`,
`diagramBottleneck`) take one array, `D.pairs[k]`.

#### Bars one ulp long (`minPersistence`)

Values are computed in double precision. On symmetric input (a crystal
lattice, a regular grid, an image with tied values) lengths that are equal in
exact geometry come out one or two ulps apart after rounding, and the diagram
holds bars about `1e-16` long: a cycle created at one rounding of a length and
filled at the next. They are real pairs of the filtration as computed, and
GUDHI reports them too, but they are rounding artifacts of the data.

Every function that returns a diagram (`persistence`, `ripsPersistence`,
`cubicalPersistence`, `zigzagPersistence` and each builder's `…Persistence`)
takes `minPersistence`, GUDHI's `min_persistence`: a finite pair is kept only
when `death − birth > minPersistence`; essential pairs are always kept. The
default 0 changes nothing. The representatives of `ripsPersistence` and the
cycles of `volumeOptimalCycles` (which takes the option too) lose exactly the
entries of the pairs left out. A threshold far above an ulp of the values and
far below any bar that matters, such as `minPersistence: 1e-12` for lattice
data at unit scale, removes the artifacts; scale it with the data.
`zigzagPersistence` measures the bars on the operations' values when they
have values (`indexPairs` then keeps every bar), and in operations otherwise.

```js
import { load, pointCloud, ripsPersistence } from '@topolab/tda';

await load();

// A triangular lattice: every edge between neighbours has length 1 in exact geometry.
const rows = [];
for (let i = 0; i < 4; i++) for (let j = 0; j < 4; j++) rows.push([i + j / 2, (j * Math.sqrt(3)) / 2]);
const lattice = pointCloud(rows);

console.log(Array.from(ripsPersistence(lattice).pairs[1])); // [0.9999999999999999, 1, 0.9999999999999999, 1, 0.9999999999999999, 1]
console.log(ripsPersistence(lattice, { minPersistence: 1e-12 }).pairs[1].length); // 0
```

### Scales and cutoffs

Every complex and diagram carries the quantity its values measure, and each
quantity has one cutoff name:

| `scale` | Values | Functions | Cutoff |
|---|---|---|---|
| `'edgeLength'` | an edge length, twice a ball radius | `ripsComplex`, `ripsPersistence` | `maxEdgeLength` |
| `'twiceRadius'` | twice the ellipsoid radius 2r | `ripsTypeEllipsoidComplex`, `ripsTypeEllipsoidPersistence` | `maxFiltration` |
| `'radius'` | the radius of a ball | `cechComplex`, `cechPersistence`, `delaunayCechComplex`, `ellipsoidalCechComplex`, `ellipsoidalCechPersistence` | `maxRadius` |
| `'squaredRadius'` | a squared radius, negative at weighted vertices | `alphaComplex`, `alphaPersistence`, `chromaticAlphaComplex`, `coupledAlphaComplex`, `orderKDelaunayMosaic`, `orderKDelaunayMosaicPersistence` | `maxSquaredRadius` |
| `'alphaSquare'` | the witness relaxation, a squared length | `witnessComplex` | `maxAlphaSquare` |
| `'epsilon'` | the wing scale ε | `wingComplex`, `wingPersistence` | `maxEpsilon` |
| `'stepLength'` | the ℓ∞ radius `j · stepSize` within which the boxes grow | `boxFiltration`, `boxFiltrationPersistence` | `stepSize`, `maxSteps` |
| `'value'` | the caller's own values | `cubicalComplex`, `cubicalPersistence`, `zigzagPersistence`, a complex built by hand | none |

So a Rips value is twice the Čech radius of the same balls, and an alpha
value is its square. The simplex dimension is capped by `maxSimplexDim`
(default 3; 2 for the ellipsoid complexes), the homology of `ripsPersistence`
by `maxDim` (default 1).

### Results are plain data

Every result is a plain object of typed arrays, numbers, strings, booleans and
arrays of them, with no methods and no memory inside WebAssembly: it is a copy
made when the call returns. Results survive `postMessage` and
`structuredClone` whole, and stay valid after `unload()`. `materialize()`
builds objects from a complex, from volume-optimal cycles or from Rips
representatives, when you ask for them.

### Errors

A call fails in one of five ways, and each has its own signature:

| What happened | What is thrown | `code` |
|---|---|---|
| A bad argument: a value of the wrong type, or out of range, or an option the function does not take | `TypeError` or `RangeError`; the message names the parameter as the API calls it (`points.coords`, `maxEdgeLength`, `coeff`, `opts`), and an option the function does not take names the function and the key (`cechPersistence: unknown option "maxDim"`) | none |
| An input an engine refuses: a complex that is not closed, an operation that does not make a zigzag, coincident points for the order-k mosaic | `RangeError` with the engine's message; where the engine names the routine that refused, the message names the API function | none |
| An input over a fixed size limit of an engine (a Rips complex above 2^25 simplices, a Rips cohomology column over 256 MiB, a dense Wasserstein problem of more than 16,777,216 entries) | `RangeError` whose message starts with `input too large:` and says what to make smaller | none |
| **The input is too large for the module's memory** | `RangeError` with **`code: 'TOO_LARGE'`** and a `details` object ([below](#too_large-the-input-does-not-fit)) | `'TOO_LARGE'` |
| A failure inside an engine (for example an ellipsoid too thin to factor in double precision), or a call before `load()` | `Error` with the engine's message | none |

`TOO_LARGE` is the only error with a `code`; every error is a `TypeError`, a
`RangeError` or an `Error`.

```js
import { load, pointCloud, ripsPersistence, persistence, zigzagPersistence, insertOp } from '@topolab/tda';

await load();

const square = pointCloud([[0, 0], [1, 0], [0, 1], [1, 1]]);
const error = (f) => { try { f(); } catch (e) { return `${e.name}: ${e.message}`; } };

console.log(error(() => ripsPersistence({ coords: [0, 0, 1, 0], d: 2 }))); // 'TypeError: points.coords must be a Float64Array, got an array; pointCloud(rows) builds a point cloud from one array of numbers per point'
console.log(error(() => ripsPersistence(square, { maxEdgeLength: -1 }))); // 'RangeError: maxEdgeLength must be non-negative, got -1'
console.log(error(() => persistence({ vertices: [0, 1], offsets: [0, 2], filtrations: [0] }))); // 'RangeError: invalid input: the complex is not closed: simplex 0 [0, 1] has the vertex 0, which is not a simplex of the complex'
console.log(error(() => zigzagPersistence([insertOp(0, [], 0), insertOp(1, [0], 1)]))); // 'RangeError: zigzag: operation 1 inserts the edge 1 with 1 face; an edge has two vertices'
```

#### `TOO_LARGE`: the input does not fit

The module declares a 4 GiB maximum, but a browser or a device may grant less,
and one allocation cannot exceed 2,147,483,647 bytes. When the module cannot
allocate what a call needs, the call throws a `RangeError` whose `code` is
`'TOO_LARGE'`. This is the expected way to learn that an input is too big:
catch it, shrink the input and call again. TypeScript users can narrow it with
the exported type `CapacityError`.

```ts
import { ripsPersistence, type CapacityError } from '@topolab/tda';

function isTooLarge(e: unknown): e is CapacityError {
  return e instanceof RangeError && (e as CapacityError).code === 'TOO_LARGE';
}

try {
  ripsPersistence(cloud, { maxDim: 1 }); // cloud: a very large point cloud
} catch (e) {
  if (!isTooLarge(e)) throw e;
  const { phase, requestedBytes, limitBytes, estimatedMaxInput, estimateUnit } = e.details;
  console.warn(`${e.message} (${phase}: ${requestedBytes} bytes asked, limit ${limitBytes})`);
  if (estimatedMaxInput !== undefined) console.warn(`about ${estimatedMaxInput} ${estimateUnit} should fit`);
}
// The module is still loaded: the next call needs no load().
```

`e.details` says what was refused and what to try:

| Field | Meaning |
|---|---|
| `function` | the API function that failed |
| `phase` | the structure being built (`edge list`, `boundary matrix`, `filtration` and so on); `'input-copy'`, `'output-copy'` or `'input-conversion'` for copying data in or out; `'allocator'` when the structure is not known |
| `requestedBytes` | the bytes the failed request asked for; 2,147,483,648, a lower bound, when the message says `at least` (a buffer the standard library refused to lay out before its size was checked) |
| `memoryBytes`, `committedBytes` | the WebAssembly memory committed when it failed (it includes free allocator space, so it is not the bytes in use) |
| `limitBytes` | the ceiling that applied: the memory size the host reached, the module maximum, the single-allocation ceiling, or the budget for a JavaScript conversion buffer |
| `declaredMaxBytes`, `allocationLimitBytes` | the module's maximum (4 GiB), even when the host refused earlier, and the single-allocation ceiling (2,147,483,647 bytes) |
| `input`, `parameters` | the sizes and parameters of the call that failed |
| `estimatedMaxInput`, `estimatedInputShape`, `estimateUnit`, `estimateMethod` | when present: a rounded-down estimate of the largest input of the same kind that should fit in a fresh instance (for example 4,728 points where 8,192 were measured to fit), and how it was derived. An estimate, not a guarantee, and absent where no whole-input estimate exists |
| `capacityEstimate`, `capacityReference` | a single-buffer ceiling, and the measured success the estimate was checked against |
| `capacityOverflow` | `true` when a size computation overflowed before any allocation was tried |

Other fields (`alignment`, `elements`, `elementBytes`, `hostConversionBudgetBytes`,
and the diagnostics `functionId`, `phaseId`, `recoveryMilliseconds`,
`inUseBytes`) are for bug reports and may change.

**Recovery.** The instance that ran out of memory is replaced before the error
is thrown, without fetching or compiling the module again. The next call works
without `load()`; results returned earlier stay valid; handles returned by
`prepareComplex` are no longer valid. The ladder engine behaves the same way.
To retry, use a smaller input (fewer points, a coarser image, a smaller
`maxEdgeLength`, `maxRadius` or `maxSimplexDim`) or the size in
`estimatedMaxInput`.

**Not covered.** `TOO_LARGE` cannot help when the operating system kills the
process, when the JavaScript heap runs out while you build a very large input
(build large inputs as typed arrays, not as arrays of objects), when the
browser terminates the page, or when the replacement instance cannot be
allocated. A trap with no allocation record is an `Error` whose `cause` is the
original `WebAssembly.RuntimeError`. Measured sizes are in
[Input size limits](#input-size-limits), and the contract is in
[`docs/NUMERICAL_CONTRACTS.md`](docs/NUMERICAL_CONTRACTS.md).

### Coefficient fields

`coeff` is the prime `p` of the coefficient field `Z/p`: any prime from 2 to
2147483647 (2^31 − 1), default 2; anything else is a `RangeError`
(`coeff must be a prime from 2 to 2147483647, got …`). The bound is where the
engines stay exact (`rust/tda-core/src/field.rs`, `src/check.ts`): a sum of
two elements stays below 2^32, a product is taken in 64 bits, an inverse comes
from a table below 2^16 and from Fermat's `a^(p − 2)` above, and 2^31 − 1, a
prime, is the largest integer a 32-bit `int` argument of the module carries. Zigzag persistence is over Z/2 only; 2D
cubical diagrams and H0 and H2 of volumes are the same over every field.

The real projective plane is where the field shows: over Z/2 it has a loop and
a void, over any odd prime neither.

```js
import { load, flatten, persistence, bettiNumbers } from '@topolab/tda';

await load();

// The 6-vertex triangulation of RP²: vertices at 0, all 15 edges at 1, 10 triangles at 2.
const triangles = [[0, 1, 2], [0, 2, 3], [0, 3, 4], [0, 4, 5], [0, 5, 1], [1, 2, 4], [2, 3, 5], [3, 4, 1], [4, 5, 2], [5, 1, 3]];
const simplices = [];
for (let v = 0; v < 6; v++) simplices.push({ vertices: [v], filtration: 0 });
for (let a = 0; a < 6; a++) for (let b = a + 1; b < 6; b++) simplices.push({ vertices: [a, b], filtration: 1 });
for (const t of triangles) simplices.push({ vertices: t, filtration: 2 });
const rp2 = flatten(simplices);

console.log(Array.from(bettiNumbers(persistence(rp2, { coeff: 2 }), 2)));          // [1, 1, 1]
console.log(Array.from(bettiNumbers(persistence(rp2, { coeff: 3 }), 2)));          // [1, 0, 0]
console.log(Array.from(bettiNumbers(persistence(rp2, { coeff: 2147483647 }), 2))); // [1, 0, 0]
```

## Usage examples

Each `js` block below is a complete module: it imports what it uses and loads
the module itself.

### Rips complex and persistence

`ripsComplex` builds the complex GUDHI's `Rips_complex` builds (the same
simplices, every value bit) by clique enumeration in the Rust core, without a
simplex tree; `maxEdgeLength` is required, and complexes above 2^25 simplices
are refused with a `RangeError` whose message starts with `input too large:`. For the diagram alone, `ripsPersistence` skips the
complex: the Rust core computes the pairs of H0 to H`maxDim` with GUDHI's
values (see [Rust persistence core](#rust-persistence-core)).

```js
import { load, pointCloud, ripsComplex, ripsPersistence, persistence } from '@topolab/tda';

await load();

// Eight points on the unit circle.
const s = Math.SQRT1_2; // cos(π/4) = √½, a constant: Math.cos and Math.sin can differ in the last bit between engines
const rows = [[1, 0], [s, s], [0, 1], [-s, s], [-1, 0], [-s, -s], [0, -1], [s, -s]];
const points = pointCloud(rows);

// The diagram alone: H0 and H1 (maxDim defaults to 1); no complex is built.
const D = ripsPersistence(points);
console.log(D.pairs.map((p) => p.length / 2)); // [8, 1]
// The loop is created with the sides, 2 sin(π/8), and destroyed with the chords 2 sin(3π/8).
console.log(Array.from(D.pairs[1]));            // [0.7653668647301797, 1.8477590650225735]

// The complex itself, up to triangles, and its persistence.
const complex = ripsComplex(points, { maxEdgeLength: Infinity, maxSimplexDim: 2 });
console.log(complex.filtrations.length);       // 92
const E = persistence(complex);
console.log(Array.from(E.pairs[1]));           // [0.7653668647301797, 1.8477590650225735]
console.log(E.pairs[1].length / 2);            // 1
```

`ripsComplex` and `ripsPersistence` take a distance matrix
`{ distances }` in place of the points (see [Data](#point-clouds-and-distance-matrices)).

### Čech and Delaunay–Čech complexes

`cechComplex` is the full Čech complex: every vertex set whose smallest
enclosing ball has radius `<= maxRadius`, up to `maxSimplexDim`, valued by that
radius. It grows combinatorially with the radius and `maxSimplexDim`. For its
**persistence** use `cechPersistence`: for
points in dimension 1 to 3 it computes on the Delaunay–Čech complex
(`delaunayCechComplex`), the faces of the Delaunay triangulation valued by the
same enclosing-ball radii. The diagrams agree below `maxSimplexDim` ([4](https://topolab.ai/tda/docs/references/#bauer-and-edelsbrunner-2017)).

```js
import { load, pointCloud, cechComplex, cechPersistence, delaunayCechComplex, persistence } from '@topolab/tda';

await load();

const s = Math.SQRT1_2; // cos(π/4) = √½, a constant: Math.cos and Math.sin can differ in the last bit between engines
const rows = [[1, 0], [s, s], [0, 1], [-s, s], [-1, 0], [-s, -s], [0, -1], [s, -s]];
const points = pointCloud(rows);

const D = cechPersistence(points, { maxRadius: Infinity, maxSimplexDim: 2 });
console.log(D.scale);                           // 'radius'
console.log(Array.from(D.pairs[1]));            // [0.38268343236508984, 1]

const full = cechComplex(points, { maxRadius: Infinity, maxSimplexDim: 2 });
const dc = delaunayCechComplex(points, { maxRadius: Infinity });
console.log(full.filtrations.length, dc.filtrations.length); // 92, 27
console.log(Array.from(persistence(full).pairs[1])); // [0.38268343236508984, 1]
```

The points lie on one circle up to rounding. For each non-obtuse triangle,
the smallest enclosing circle is the circumcircle of radius 1. For an
obtuse triangle its diameter is the longest side. Both builders use the same
radius. The relative error is at most 2^-44 and the typical error is within one ulp (see
[docs/NUMERICAL_CONTRACTS.md](docs/NUMERICAL_CONTRACTS.md), "Čech and
Delaunay–Čech filtration values"). On input in general position the two
diagrams agree bit for bit below `maxSimplexDim`; on input whose ties are not
exact in double precision (grids at 0.1 spacing, points on a circle) they
agree to within a few ulps.

For Hₖ, set `maxSimplexDim` to at least k + 1. In the highest dimension
retained, missing simplices can leave cycles unfilled. The full Čech and
Delaunay–Čech complexes can then give different diagrams. With
`complex: true` it returns the Delaunay–Čech complex for points in dimension 1
to 3; for the full complex call `cechComplex`. Above dimension 3
`cechPersistence` computes on the full complex, whose values are monotone as
built (the builder raises a coface that rounding put below a face, by at most a few ulps). Repeated points keep their first copy. Degenerate input
(lattices, cospherical, collinear, coplanar and repeated points) is handled by
the triangulation's symbolic perturbation rather than a fallback.

### Alpha complex (weighted or unweighted)

`alphaComplex` takes points in 3D and, optionally, one weight per point (a
squared radius, finite and non-negative); a vertex enters at minus its weight only when the site lies in its own power cell.
`maxSquaredRadius` drops the simplices valued above it; the filtration is
monotone, so what is left is a closed complex.

```js
import { load, pointCloud, alphaComplex, alphaPersistence, bettiNumbers } from '@topolab/tda';

await load();

const points = pointCloud([[1, -1, -1], [-1, 1, -1], [-1, -1, 1], [1, 1, 1], [2, 2, 2]]);
const weights = [4, 4, 4, 4, 1];

const complex = alphaComplex(points, { weights });
console.log(complex.filtrations.length);        // 29
console.log(complex.filtrations[0]);            // -4

const D = alphaPersistence(points, { weights });
// Between the six edges (at -2) and the triangles (at -4/3): one component, three loops.
console.log(Array.from(bettiNumbers(D, -1.5))); // [1, 3, 0, 0]
console.log(Array.from(D.pairs[2]));            // [-1.3333333333333333, -1]
```

Without a cutoff, near-degenerate input can end with very large values for
the last tetrahedra: genuine values, rarely wanted.

Every cloud is built at its exact affine rank, so a cloud that is flat only up
to rounding (points `o + s a + t b` with decimal `a`, `b`) is a 3D complex of
very thin tetrahedra. `relativeProjectionTolerance` (on `alphaComplex`, `alphaPersistence`
and `delaunayCechComplex`; a finite number `>= 0`, default off) asks for the
projection instead: a cloud of full exact rank whose least-squares line
(tried first) or plane moves no point farther than `relativeProjectionTolerance` times its
extent (the largest distance from the centroid) is projected onto it, and the
result carries `projectionInfo: { rank, maxDistance }` (the dimension used and the
largest distance a point moved). The result is the exact complex of the
projected points (computed in double), not of the input; exactly flat input
is never changed. For unweighted input every radius-scale diagram is within
bottleneck distance `maxDistance` of the input's (alpha's squared radii: a
pair at radius r moves by at most `2 r maxDistance + maxDistance^2`); no such
bound is claimed for weighted input.

### Ellipsoid complex (Rips-type)

The Rips-type ellipsoid complex ([7](https://topolab.ai/tda/docs/references/#canova-et-al)). Each point gets an anisotropic ellipsoid oriented by a local PCA frame, an edge appears when two ellipsoids first touch, and higher simplices come from flag expansion.

This is a **flag complex**, which is what the paper builds and says it builds (Def. 2.2: "the Rips-type ellipsoid complex is a *flag complex*"). It is **not a nerve** and no nerve lemma applies to it. The paper's §2.1 considers the Čech-like nerve variant and rejects it as computationally too expensive; the package implements that variant separately as `ellipsoidalCechComplex` below.

Values are **twice the birth radius**, on the 2r scale (`'twiceRadius'`), so `axes: 1` (balls) reproduces `ripsComplex` exactly, and the cutoff is `maxFiltration`. This matches the reference implementation's own radius-to-Rips conversion.

```js
import { load, pointCloud, ripsTypeEllipsoidComplex, ripsTypeEllipsoidPersistence, ellipsoids } from '@topolab/tda';

await load();

// Twelve points on an ellipse with semi-axes 2 and 1, at the irregular angles 2π(i + delta[i]) / 12: evenly
// spaced points would tie their nearest neighbours by symmetry, and the complex would hang on how ties break.
const round5 = (x) => Math.round(x * 1e5) / 1e5; // Math.cos and Math.sin can differ in the last bit between engines
const delta = [0, 0.09, -0.1, 0.22, 0.15, -0.07, -0.08, 0.11, -0.19, 0, -0.06, 0.01];
const rows = delta.map((d, i) => [round5(2 * Math.cos((2 * Math.PI * (i + d)) / 12)), round5(Math.sin((2 * Math.PI * (i + d)) / 12))]);
const points = pointCloud(rows);
const opts = { neighbors: 4, axes: 2, maxSimplexDim: 2 };

console.log(ripsTypeEllipsoidComplex(points, opts).filtrations.length); // 298
const D = ripsTypeEllipsoidPersistence(points, opts);
console.log(Array.from(D.pairs[1]));            // [1.3574889277338271, 3.668906486762351]

// The fitted ellipsoids, for drawing: at value f, ellipsoid i has semi-axes (f / 2) · semiAxes along frame.
const [first] = ellipsoids(points, { neighbors: 4, axes: 2 });
console.log(first.center, first.semiAxes);      // [2, 0], [1, 0.5]
```

`neighbors` is the local PCA neighbourhood size `k`, counting the point
itself and clamped to the number of points. `axes` is either a ratio `q >= 1`
(the leading `d − 1` semi-axes have length 1, the normal one `1/q`) or
`'pca'`, which takes the semi-axes from the normalized local singular values
with a 1e-4 floor. The paper reports `'pca'` performing slightly worse than a
fixed ratio (Appendix 8.1, Fig. 14); `k = 17`, `q = 2` are its best reported
classification settings (§8.2).

Without `maxFiltration` every pair of ellipsoids eventually touches, so the
proximity graph is complete and flag expansion enumerates all C(n,3) triples,
as the Rips builder does for the same reason. A cutoff both keeps the graph
sparse and lets the pruning bound skip pairs before the solver runs.
`ellipsoids` returns the fitted ellipsoids themselves, the same fit the
complex uses, so a drawing matches the complex.

### Ellipsoidal Čech complex (a true nerve)

The ellipsoidal Čech complex ([22](https://topolab.ai/tda/docs/references/#giunti-hill-and-ye)). The same ellipsoids as the Rips-type builder above (the same local-PCA fitting and options), but a simplex enters only when the ellipsoids of **all** its vertices share a common point, not when they merely touch pairwise.

This one **is a nerve**, and the argument is short enough to state rather than cite:

1. At every radius the sets are ellipsoids, hence convex.
2. An intersection of convex sets is convex, so every subfamily intersection is empty or contractible.
3. A cover whose finite intersections are all contractible is a *good cover*, and the nerve lemma applies to it.
4. The complex built here is by definition that nerve.
5. Growing the radius induces the inclusions of covers and hence of nerves, so the statement holds at every scale simultaneously.

So the persistence of this filtration is the persistence of the growing union of ellipsoids, a guarantee the flag complex does not have, because pairwise intersection does not imply a common point. (The source paper's Fig. 1 is exactly three ellipses that meet pairwise long before they meet as a triple.)

Values are **the radius** (scale `'radius'`, cutoff `maxRadius`). Each edge enters at half its Rips-type value. A higher simplex can enter later than its last edge.

```js
import { load, pointCloud, ellipsoidalCechComplex, ellipsoidalCechPersistence, ripsTypeEllipsoidPersistence } from '@topolab/tda';

await load();

// The twelve points of the example above.
const round5 = (x) => Math.round(x * 1e5) / 1e5; // Math.cos and Math.sin can differ in the last bit between engines
const delta = [0, 0.09, -0.1, 0.22, 0.15, -0.07, -0.08, 0.11, -0.19, 0, -0.06, 0.01];
const rows = delta.map((d, i) => [round5(2 * Math.cos((2 * Math.PI * (i + d)) / 12)), round5(Math.sin((2 * Math.PI * (i + d)) / 12))]);
const points = pointCloud(rows);
const opts = { neighbors: 4, axes: 2, maxSimplexDim: 2, maxRadius: 3 };

console.log(ellipsoidalCechComplex(points, opts).filtrations.length); // 235

// The longest bar of one dimension's pairs.
const longest = (p) => {
  let best = 0;
  for (let i = 2; i < p.length; i += 2) if (p[i + 1] - p[i] > p[best + 1] - p[best]) best = i;
  return [p[best], p[best + 1]];
};
const nerve = ellipsoidalCechPersistence(points, opts);
const flag = ripsTypeEllipsoidPersistence(points, { neighbors: 4, axes: 2, maxSimplexDim: 2 });
console.log(longest(nerve.pairs[1]));           // [0.6787444638669136, 2.1124389665719403]
// The same loop in the flag complex, on the edge-length scale: created at twice the radius, destroyed at 3.67 (radius 1.83).
console.log(longest(flag.pairs[1]));            // [1.3574889277338271, 3.668906486762351]
console.log(nerve.pairs[1].length / 2, flag.pairs[1].length / 2); // 2, 1
```

Two things you can check, and which the test suite does:

- **`axes: 1` reproduces `cechComplex`.** With isotropic ellipsoids the minimal intersection radius of a family is the minimum enclosing ball radius of its centres, so the two builders agree simplex for simplex (measured to 1.8e-16 in 2D and 3.0e-16 in 3D).
- **The nerve is a subcomplex of the flag complex, never the reverse**, and each shared simplex enters no earlier in it, on a common scale. The 1-skeletons agree bit for bit: an edge's radius here is half its Rips-type value, because the minimal intersection radius of a pair is the pairwise touch radius.

What the difference buys is a property of the cloud, not a constant. On the `noisy_circle_2d` fixture (60 points, `neighbors: 8`, `axes: 2`) the H1 loop is created at the same scale in both (radius 0.139, edge length 0.278) and destroyed at radius 1.792 in the nerve against edge length 2.459 (radius 1.229) in the flag complex: a length of 1.653 against 1.090 on the radius scale. Over all 34,220 triangles the nerve/flag birth ratio on a common scale has median 1.000000, p99 1.3428 and maximum 1.5219, so the max-of-edges shortcut is exact for the typical triple and badly optimistic for a fifth of them. On the `ellipse_2d` fixture the same comparison gains only 1.2%. Both are pinned in `test/canonical_datasets.test.mjs`.

The second H₁ interval in the nerve is short, about [1.960216, 1.967157). Three ellipses intersect pairwise before they share a common point. The flag complex adds the triangle with the last edge, so it has only the longer interval.

The solver bounds the intersection radius from above with a common point and from below by convex duality. The default relative tolerances are 1e-6 for pairs and 1e-10 for larger families. When a face determines the contact, the simplex takes the stored face value, including its rounding. See `rust/tda-core/src/ellipsoid/cech.rs`.

Cost: without `maxRadius` every family eventually shares a point, so the complex is the same *set* of simplices as the uncapped flag complex and every triple costs a solve rather than a max of three numbers (measured on 60 points with a full 2-skeleton: 94–115 ms against 40–46 ms). Pass a cutoff.

### Wing complex (2D, flag / Rips-type)

The (q, θ)-wing complex at scale ε ([39](https://topolab.ai/tda/docs/references/#weng-and-zhao-2026)). **2D only.** The complex is the **flag complex (Rips-type)** of pairwise wing intersection, not a nerve. Values on the wing scale ε (`'epsilon'`, cutoff `maxEpsilon`).

The (q, θ)-wing at scale ε has a shared half-segment of length qε and wing edges of length ε at angle θ. q ∈ [0,1] is the ratio of the shared half-segment to ε. θ is in radians, with 0 < θ ≤ π/2 in this implementation. ε is the scale. See [39](https://topolab.ai/tda/docs/references/#weng-and-zhao-2026), §3.1, Eqs. 3.2–3.5 and Definition 5.

`neighborhoodScale` (Python and Rust `neighborhood_scale`) describes the fit. For fitted normals use the mean distance to the available k nearest other points plus 10⁻¹⁸. Use +∞ for supplied normals or an isolated point.

`normals` is either a neighbour count `k >= 2` (the builder estimates unit normals by an osculating-circle fit on the `k` nearest neighbours) or the unit normals themselves, `[x0, y0, x1, y1, …]`.

```js
import { load, pointCloud, wingComplex, wingPersistence, wings } from '@topolab/tda';

await load();

// Twelve points on an ellipse with semi-axes 2 and 1, at the irregular angles 2π(i + delta[i]) / 12 (evenly
// spaced points would tie their nearest neighbours by symmetry).
const round5 = (x) => Math.round(x * 1e5) / 1e5; // Math.cos and Math.sin can differ in the last bit between engines
const delta = [0, 0.09, -0.1, 0.22, 0.15, -0.07, -0.08, 0.11, -0.19, 0, -0.06, 0.01];
const rows = delta.map((d, i) => [round5(2 * Math.cos((2 * Math.PI * (i + d)) / 12)), round5(Math.sin((2 * Math.PI * (i + d)) / 12))]);
const points = pointCloud(rows);
const opts = { q: 1 / 3, theta: Math.PI / 2, normals: 6, maxSimplexDim: 2 };

const D = wingPersistence(points, opts);
console.log(Array.from(D.pairs[1]));            // [0.6453742279525182, 1.8232000035322347]

// The wings the complex was built from, for drawing: at scale eps, wing i is the hexagon point + eps · outline[v].
const w = wings(points, { q: 1 / 3, theta: Math.PI / 2, normals: 6 });
console.log(w[0].normalSource, w[0].point);     // 'osculating', [2, 0]

// Fed back as normals, the estimated normals reproduce the complex bit for bit.
const a = wingComplex(points, opts);
const b = wingComplex(points, { ...opts, normals: w.flatMap((x) => x.normal) });
console.log(a.filtrations.every((f, i) => Object.is(f, b.filtrations[i])) && a.vertices.every((v, i) => v === b.vertices[i])); // true
```

This matters more here than it does for the ellipsoids. With a neighbour count the builder *estimates* the normals, and a wing is defined by its normal: re-estimating them in a renderer produces a different wing than the one whose birth is on the barcode. So `wings` returns the builder's own: feeding `w.flatMap((x) => x.normal)` back in as `normals` reproduces the complex **bit for bit**, which `test/wing.test.mjs` pins on `noisy_circle_2d`, `ellipse_2d`, `dogbone_2d` and a unit circle across 24 (cloud, k, q, θ) combinations.

The k nearest neighbours of a point are the k smallest (squared distance, index) pairs: among neighbours at the same distance the lower indices win. `normalSource` says where each normal came from: `'supplied'`, `'osculating'` (the circle fit), `'tangent'` (the fit was singular or its radius exceeded 1e6 times the local kNN scale, so the PCA tangent took over) or `'isolated'`. `curvatureRadius / neighborhoodScale` is the ratio that clamp tests, so you can see how close a point came to the fallback. Estimated normals carry the failure modes the source paper does not address, because it uses exact second-derivative normals: at an inflection the osculating centre jumps sides and the normal flips, noise can reverse a wing outright, and `k` has to sit between the noise scale and the feature scale. A wing drawn from an estimated normal is exactly as trustworthy as the birth that normal produced.

### order-k Delaunay mosaic (multicover, fixed k)

**Guarantee: exact (order-k Delaunay nerve).** The sublevel sets of this
filtration are homotopy equivalent to the k-fold cover
`Cover_k(X, r) = {x : |B(x, r) ∩ X| ≥ k}` at every radius, and the equivalence
commutes with the inclusions: the "Almost Nerve" lemma ([16](https://topolab.ai/tda/docs/references/#edelsbrunner-and-osang-2018)). So the
persistence of this filtration **is** multicover persistence; it is not an
approximation and carries no `(1+ε)` tag. `k = 1` is the ordinary alpha
complex.

The model is the order-k Delaunay mosaic, built level by level from a
single order-1 weighted Delaunay triangulation per level ([17](https://topolab.ai/tda/docs/references/#edelsbrunner-and-osang-higher-order-delaunay-mosaics), Algorithm 1) over the package's exact 3D regular
triangulation (Rust): no 4-dimensional triangulation. Translations
preserve every input bit. Level sites use exact subset sums and exact lifted
heights; expansion predicates decide signs that the floating-point filters
cannot certify. Filtration values retain the 2^-44
relative accuracy contract in [NUMERICAL_CONTRACTS](docs/NUMERICAL_CONTRACTS.md).

Vertex ids in the result index into `mosaicVertices`, **not** into the
points: a vertex of the order-k mosaic stands for a k-subset of the input (the
k points nearest to its order-k Voronoi domain).

```js
import { load, pointCloud, orderKDelaunayMosaic, orderKDelaunayMosaicPersistence } from '@topolab/tda';

await load();

// 30 points in the unit cube from a fixed generator (Park–Miller), so the output is reproducible.
let seed = 1;
const random = () => (seed = (seed * 48271) % 2147483647) / 2147483647;
const points = pointCloud(Array.from({ length: 30 }, () => [random(), random(), random()]));

const cover = orderKDelaunayMosaic(points, { k: 2 });
console.log(cover.mosaicVertices.length);         // 158
// Vertex 0 stands for input points 0 and 3.
console.log(cover.mosaicVertices[0]);             // [0, 3]
console.log(cover.filtrations.length);            // 3439
console.log(cover.diagnostics.incompleteRhomboidIntervals); // 0

const D = orderKDelaunayMosaicPersistence(points, { k: 2, coeff: 3 });
console.log(D.pairs.map((p) => p.length / 2));    // [65, 98, 38, 0]
```

Limits worth knowing:

- **Unweighted points only.** The level-by-level construction rests on ([17](https://topolab.ai/tda/docs/references/#edelsbrunner-and-osang-higher-order-delaunay-mosaics), Thm. 5), which does not hold for weighted points.
- **3D only**, and the input must have full 3D affine rank: coplanar,
  collinear and coincident clouds are refused instead of degrading. Duplicate
  points are refused by name, and so is exactly cospherical input that makes
  two order-k sites coincide: an integer grid or an unjittered close packing
  does that from `k = 2` on, so **jitter your lattices**. At least `k + 3`
  points are needed.
- **Reproducible bit for bit**, including on cospherical input, because the
  per-level weighted Delaunay is a function of its input: exact predicates,
  ties broken by a symbolic perturbation with a fixed priority.
- **Cost grows quickly with k.** Measured on a jittered FCC packing of 512
  spheres at k = 4: 19,418 mosaic vertices and 414,941 simplices, built in
  1.4 s natively at `-O2`. Bounding `maxSquaredRadius` is the usual way to keep
  a browser call cheap.
- Generically the mosaic is **not simplicial** for k ≥ 2 in 3D (generation-2
  cells are octahedra). Each is split along a main diagonal, with the new
  simplices carrying the cell's own radius, so every sublevel set is a
  subdivision of the mosaic's rather than a different space.
- Values are **squared** radii, as in the alpha complex. `maxSquaredRadius` is
  optional; a supplied value must be positive.
- `diagnostics.cellsWithNonfiniteSquaredRadius` counts mosaic **cells** with a nonfinite squared radius,
  including vertices, before cutoff and dimension filtering. Finite radii are retained.
  `diagnostics.squaredRadiusReference` is four times the squared bounding-box diagonal,
  or +∞ for a zero diagonal. Returned radii may exceed this reference. `diagnostics.incompleteRhomboidIntervals`
  must be 0.

### Box filtration (2D/3D, a nerve)

The box filtration ([2](https://topolab.ai/tda/docs/references/#alvarado-gupta-and-krishnamoorthy)).
Each point starts as a degenerate box and grows, one step of `stepSize` (π in
the paper) at a time, inside the ℓ∞ ball of radius `j · stepSize` around
itself. Expansion pays when it covers other points, each worth
`weight` (the paper's α), for less than it costs in added width, each unit of
which costs `1 − weight`. Because the boxes grow asymmetrically and at
different rates per axis, the cover adapts to how the points are laid out.

**Guarantee: this one is a nerve.** Axis-aligned boxes have the Helly property
axis by axis, so a family of boxes that intersects pairwise already shares a
common point (the paper's Lemma 2.24). The flag complex of the box-intersection
graph therefore *is* the nerve of the cover, and the nerve lemma applies in
full. That is the opposite of the situation for the wing and ellipsoid
complexes above, which are flag complexes with no nerve claim available.

```js
import { load, pointCloud, boxFiltration, boxFiltrationPersistence } from '@topolab/tda';

await load();

const round5 = (x) => Math.round(x * 1e5) / 1e5; // Math.cos and Math.sin can differ in the last bit between engines
const rows = [];
for (let i = 0; i < 12; i++) rows.push([round5(Math.cos((2 * Math.PI * i) / 12)), round5(Math.sin((2 * Math.PI * i) / 12))]);
const points = pointCloud(rows);
const opts = { stepSize: 0.1, weight: 0.5, maxSimplexDim: 2 };

const box = boxFiltration(points, opts);
console.log(box.numSteps, box.numEdges, box.diagnostics.iterationCapHits); // 19, 66, 0

// Every value is a whole number of steps times stepSize: steps 9 and 14 here (14 · 0.1 is 1.4000000000000001 in double).
const D = boxFiltrationPersistence(points, opts);
console.log(Array.from(D.pairs[1]));            // [0.9, 1.4000000000000001]
```

**Values are quantized to multiples of `stepSize`.** This is the
construction, not a rounding artefact: boxes grow in whole steps, so every
birth and death is exactly `j · stepSize`. Three consequences:

- A bar one step long means "appeared and vanished between two consecutive grid
  values". It is a statement about the resolution you chose, not about noise.
- Halving the step doubles the resolution and roughly doubles the cost. On the
  `dogbone_2d` fixture at `weight` 0.5, a step of 0.3 loses the neck-corridor
  loop entirely, 0.1 shows all three features at 2, 2 and 1 steps, and 0.05
  shows them at 4, 4 and 2.
- Diagrams computed at different step sizes are not comparable bar for bar; a
  bottleneck distance between them largely measures the difference in grids.

Other limits worth knowing:

- **2D and 3D only**, point cover only. The paper's pixel cover, its
  cover-graph construction and k-optimal expansion are not implemented.
- **Duplicate points are accepted** and connect at value 0, as do collinear
  clouds and a single point. This differs from the order-k mosaic, which refuses
  duplicates because they break the order-k mosaic; here a duplicate is just
  two cover elements that always coincide.
- **Reproducible bit for bit** on all input, degenerate included. The step
  index is an integer, box corners come from closed-form interval arithmetic,
  and the intersection tests are exact interval comparisons with no epsilon.
- **`weight` is the knob that matters.** At 0 boxes never grow and the complex
  stays discrete; at 1 every box fills its whole neighbourhood, which makes the
  result the ℓ∞ Rips filtration sampled on the grid. Values around 0.5 are
  what the paper's experiments use.
- **Uncapped runs end in a complete complex**, because the paper's `m` is the
  first step whose neighbourhood covers the whole cloud. Use `maxSteps` to stop
  earlier; `maxBirthStep` reports the last step at which an edge entered.
- **No LP solver ships.** The paper solves a linear program per box per step.
  That program does not separate per coordinate (a counterexample is pinned in
  the native suite), but its objective is L♮-convex, so exact steepest descent
  with a closed-form line search finds the global optimum, and an exact
  zero-cost widening pass replaces the paper's binary search for the largest
  optimal box. `diagnostics.iterationCapHits` must be 0.
- `boxes: true` returns `boxes[step][i] = { lower, upper }` for renderers that
  want to draw the cover growing. It is opt-in because it costs
  `(numSteps + 1) · n` box records. The build holds every box at every step
  either way, so `(numSteps + 1) · n · 2d` box coordinates of 2^28 or more are
  refused (`input too large:`) with `boxes: false` too.

### Euclidean witness complex

*Weak* (relaxed) witness complex only ([11](https://topolab.ai/tda/docs/references/#de-silva-and-carlsson-2004)), relaxed as in ([6](https://topolab.ai/tda/docs/references/#boissonnat-guibas-and-oudot-2009)) (the definitions are stated at the top of `rust/tda-core/src/geometry/witness.rs`): the semantics of GUDHI's `Euclidean_witness_complex`, the same complex wherever the landmarks agree; the strong witness complex is not implemented. Landmarks are chosen from the input points by deterministic farthest-point sampling (the greedy permutation, fixed starting index 0, an exact tie to the smallest index), not at random, so the same input always gives the same landmarks. The sampler is an edited port of GUDHI's `choose_n_farthest_points`. Vertex ids in the result index the landmarks in selection order, not the input points. Values are squared relaxations (`'alphaSquare'`, cutoff `maxAlphaSquare`).

```js
import { load, pointCloud, witnessComplex, persistence } from '@topolab/tda';

await load();

// 40 witnesses on the unit circle, 10 of them chosen as landmarks. The angles 2π(i + 0.3 u) / 40 are irregular, u
// from a fixed generator (Park–Miller): evenly spaced points would tie the farthest-point choice of landmarks.
const round5 = (x) => Math.round(x * 1e5) / 1e5; // Math.cos and Math.sin can differ in the last bit between engines
let seed = 1;
const random = () => (seed = (seed * 48271) % 2147483647) / 2147483647;
const rows = [];
for (let i = 0; i < 40; i++) {
  const a = (2 * Math.PI * (i + 0.3 * random())) / 40;
  rows.push([round5(Math.cos(a)), round5(Math.sin(a))]);
}
const complex = witnessComplex(pointCloud(rows), { numLandmarks: 10, maxAlphaSquare: 2, maxSimplexDim: 2 });
console.log(complex.filtrations.length);        // 127
console.log(Array.from(persistence(complex).pairs[1])); // [0, 1.9171547161999998]
```

Nearest landmarks come from the kd-tree in `rust/tda-core/src/geometry/kdtree.rs` (2D and 3D,
more than 64 landmarks) or a scan of all landmarks (otherwise), computed only
as far as the enumeration reads them.

### Chromatic and coupled alpha complexes

Construct one filtered chromatic Delaunay triangulation, select subcomplexes by colour, or construct all prefix layers at once. By default, coupled alpha uses X and its complement, retaining input indices. For X and the whole cloud, set `encoding: 'subset-x-and-all-points'`. The vertices of X then precede the entire cloud. For nested layers, pass `{ colors, layers }` to `chromaticAlphaComplex`, with each colour giving the first layer that contains the point. Vertex labels and global simplex indices identify the inclusions. See [Chromatic alpha complexes](docs/CHROMATIC_ALPHA.md).

```js
import { load, pointCloud, coupledAlphaComplex, materialize, flatten, persistence } from '@topolab/tda';

await load();

const colors = [0, 0, 0, 1];
const points = pointCloud([[-1, 0], [1, 0], [0, 1.5], [0, 0.4]]);
const upper = coupledAlphaComplex(points, { colors, maxSimplexDim: 2 });
const lower = materialize(upper).filter((s) => s.vertices.every((v) => colors[v] === 0));
console.log(upper.filtrations.length, lower.length);  // 14, 7

// Over Z/2 the H1 interval of X is [1, 169/144); the whole complex has no H1.
console.log(Array.from(persistence(flatten(lower, 'squaredRadius')).pairs[1])); // [1, 1.1736111111111112]
console.log(Array.from(persistence(upper).pairs[1]));  // []
```

### Fused build and persistence

`cechPersistence`, `alphaPersistence`, `orderKDelaunayMosaicPersistence`,
`ripsTypeEllipsoidPersistence`, `ellipsoidalCechPersistence`, `wingPersistence` and
`boxFiltrationPersistence` build their builder's complex and reduce it in one
call; no simplex leaves WebAssembly. Each takes the builder's options plus
`coeff` and `complex`. Its diagram has the pairs `persistence(xComplex(…))`
has (as a multiset), and with `complex: true` the result also carries
`complex`, exactly what `xComplex` returns, extras included; without it there
is no `complex` field. One difference: `cechPersistence` computes on the
Delaunay–Čech complex for points in dimension 1 to 3 (see above). The Rips
complex has `ripsPersistence`, which builds no complex;
for the witness and coupled alpha complexes call `persistence`.

```js
import { load, pointCloud, boxFiltration, boxFiltrationPersistence, persistence } from '@topolab/tda';

await load();

const round5 = (x) => Math.round(x * 1e5) / 1e5; // Math.cos and Math.sin can differ in the last bit between engines
const rows = [];
for (let i = 0; i < 12; i++) rows.push([round5(Math.cos((2 * Math.PI * i) / 12)), round5(Math.sin((2 * Math.PI * i) / 12))]);
const points = pointCloud(rows);
const opts = { stepSize: 0.1, weight: 0.5, maxSimplexDim: 2 };

const D = boxFiltrationPersistence(points, { ...opts, complex: true });
console.log(D.complex.numSteps, D.complex.filtrations.length);      // 19, 298
console.log(Object.keys(boxFiltrationPersistence(points, opts)));    // ['pairs', 'scale', 'coeff']

const E = persistence(boxFiltration(points, opts));
console.log(D.pairs.every((p, k) => p.length === E.pairs[k].length && p.every((x, i) => x === E.pairs[k][i]))); // true
```

### Betti numbers and curves

`bettiNumbers(diagram, t)` and `bettiCurve(diagram, grid)` read a diagram:
entry `k` counts the pairs of Hₖ with `birth <= t < death` (an essential
class at every `t >= birth`, `Infinity` included), the rank of Hₖ of the
complex of the simplices valued `<= t`. One entry or curve per
dimension of the diagram; the grid may be in any order. They run in the
Rust core (so `load()` first, as for every other function of a diagram); the
cost is one persistence computation plus O((pairs + grid) log pairs).

```js
import { load, pointCloud, ripsPersistence, bettiNumbers, bettiCurve } from '@topolab/tda';

await load();

const s = Math.SQRT1_2; // cos(π/4) = √½, a constant: Math.cos and Math.sin can differ in the last bit between engines
const rows = [[1, 0], [s, s], [0, 1], [-s, s], [-1, 0], [-s, -s], [0, -1], [s, -s]];
const D = ripsPersistence(pointCloud(rows));

console.log(Array.from(bettiNumbers(D, 1)));    // [1, 1]
const curves = bettiCurve(D, [0, 0.5, 1, 1.5, 2]);
console.log(Array.from(curves[0]));             // [8, 8, 1, 1, 1]
console.log(Array.from(curves[1]));             // [0, 0, 1, 1, 0]
```

### Bottleneck and Wasserstein distances

`diagramBottleneck(D, E)` and `diagramWasserstein(D, E, { order, internalP })`
compare the pairs of one homology dimension, each a flat
`[birth, death, …]` array (`A.pairs[k]`), and return
`{ distance, matching }`: `matching` lists matched index pairs
`[i0, j0, i1, j1, …]` into `D` and `E`, with `-1` for the diagonal. `order`
(the Wasserstein q, finite and ≥ 1) is required, as GUDHI defaults to 1 and
Dionysus and giotto-tda to 2; `internalP`, the ground metric `L_p`, defaults to
`Infinity` (GUDHI's). Essential points are matched among their own kind by
their finite coordinate; different counts give `Infinity` (as GUDHI and Hera),
with an empty matching. Both are exact, and both are the code of
`@topolab/ot`, with its signatures, checks and messages.

```js
import { load, diagramBottleneck, diagramWasserstein } from '@topolab/tda';

await load();

const D = [0, 2, 1, 3];
const E = [0, 2.5];

const b = diagramBottleneck(D, E);
console.log(b.distance);                        // 1
// D's (0, 2) goes to the diagonal, D's (1, 3) to E's (0, 2.5).
console.log(Array.from(b.matching));            // [0, -1, 1, 0]

// W2 with the L∞ ground metric: (0, 2) to (0, 2.5) costs 0.5, (1, 3) to the diagonal 1, so √(0.5² + 1²).
const w = diagramWasserstein(D, E, { order: 2 });
console.log(w.distance);                        // 1.118033988749895
console.log(Array.from(w.matching));            // [0, 0, 1, -1]
```

To compare two point clouds, compare their diagrams one dimension at a time,
`diagramBottleneck(A.pairs[1], B.pairs[1])`.

### Persistence landscapes

`persistenceLandscape(pairs, { grid, layers })` returns `layers` arrays,
`landscape[k − 1][i] = λ_k(grid[i])`: λ_k(t) is the k-th largest of
`max(0, min(t − birth, death − t))` over the finite pairs. Essential pairs
carry no tent.

```js
import { load, persistenceLandscape } from '@topolab/tda';

await load();

// Two nested pairs, (0, 4) and (1, 3).
const [first, second] = persistenceLandscape([0, 4, 1, 3], { grid: [0, 1, 2, 3, 4], layers: 2 });
console.log(Array.from(first));                 // [0, 1, 2, 1, 0]
console.log(Array.from(second));                // [0, 0, 1, 0, 0]
```

### Filtration parameters across languages

Prime modulus p for the coefficient field 𝔽ₚ. This describes `coeff`, `coeff_field` and `modulus`. The coefficients of representatives are elements of that field.

Maximum edge length in input distance units, inclusive. The Rips filtration value of a simplex is its diameter. Ordinary Rips uses `maxEdgeLength` or `max_edge_length` for the Rust `threshold`.

For alpha and the high-level order-k builder, pass a positive squared cutoff or omit it for no limit in TS and Python. Rust alpha and the corresponding high-level order-k entry points also interpret nonpositive values and NaN as unbounded. Weighted alpha compares power values. Chromatic alpha accepts zero as a real cutoff.

### Persistence images

`persistenceImage(pairs, { resolution, bounds, sigma, weightPower })` ([1](https://topolab.ai/tda/docs/references/#adams-et-al-2017)): each finite pair with `death > birth` adds
`persistence^weightPower` times the integral of the normalized Gaussian over each
pixel. Its centre is `(birth, persistence)` and standard deviation is `sigma`
(default 0.1). Bounds are pixel edges. With σ = 1 the pair [0, 1) contributes
0.1466314963084118 to [−0.5, 0.5] × [0.5, 1.5]. `resolution` is `n` for `n × n` or `[rows, columns]`, NumPy's order:
rows along persistence (row 0 the lowest), columns along birth. `bounds`
defaults to `'auto'`: the finite pairs' births and persistences padded by
10 %, persistence from 0. The result is `{ values, shape, bounds }`, `values`
row-major, the shape of an image (`cubicalPersistence` takes it).

```js
import { load, persistenceImage } from '@topolab/tda';

await load();

const image = persistenceImage([0, 4, 1, 3], { resolution: [20, 20] });
console.log(image.shape, image.values.length);  // [20, 20], 400
console.log(image.bounds);                      // { birthMin: -0.1, birthMax: 1.1, persMin: 0, persMax: 4.4 }
```

`image.values` is a fixed-length feature vector (400 numbers here) for a
learning pipeline.

### Cubical complexes (images and volumes)

The cubical functions take `{ values, shape }` in NumPy's order (see
[Images and volumes](#images-and-volumes)) and use the **top-dimensional-cell
filtration (T-construction)** by default: each value belongs to a pixel or
voxel, and every lower cell enters at the smallest value of the pixels
containing it. `cubicalComplex` returns every cell as typed arrays in bitmap
order (value, cell dimension, bitmap position): `cells[i]` is the cell's
position in the bitmap of `2 · shape[a] + 1` positions along axis `a`,
numbered row-major (the pixel at `(p0, p1, …)` is the cell at
`(2 p0 + 1, 2 p1 + 1, …)`; GUDHI's `Bitmap_cubical_complex` numbering),
`dims[i]` its dimension and `filtrations[i]` its value (-0 when those pixels
carry both -0 and +0, the minimum in the IEEE total order). They are computed
by the Rust core, without building a bitmap.

```js
import { load, cubicalComplex, cubicalPersistence, bettiCurve } from '@topolab/tda';

await load();

// 1D (a time series): 5 vertices and 6 edges; the first cell is the vertex at 0.5.
const series = cubicalComplex({ values: Float64Array.of(1.0, 2.5, 1.5, 3.0, 0.5), shape: [5] });
console.log(series.cells.length, series.dims[0], series.filtrations[0]); // 11, 0, 0.5

// 2D (a grey-scale image, 5 × 5): a ring at 0 around a pixel at 100.
const ring = Float64Array.of(
  100, 100, 100, 100, 100,
  100,   0,   0,   0, 100,
  100,   0, 100,   0, 100,
  100,   0,   0,   0, 100,
  100, 100, 100, 100, 100
);
const D = cubicalPersistence({ values: ring, shape: [5, 5] });
console.log(D.pairs.map((p) => Array.from(p))); // [[0, Infinity], [0, 100], []]
// Classes present at each grey level (intervals are [birth, death)).
console.log(bettiCurve(D, [0, 50, 100]).map((c) => Array.from(c))); // [[1, 1, 1], [1, 1, 0], [0, 0, 0]]

// 3D (a volume, 3 × 3 × 3): a shell at 0 around a voxel at 7.
const shell = new Float64Array(27);
shell[13] = 7;
console.log(Array.from(cubicalPersistence({ values: shell, shape: [3, 3, 3] }).pairs[2])); // [0, 7]
```

For a 2D **vertex lower-star filtration (V-filtration)**, pass
`construction: 'V'`: each value belongs to a grid vertex, and every edge and
square enters at the largest value of its vertices. The implementation is the
Rust core's primal/planar-dual union-find over F₂ ([31](https://topolab.ai/tda/docs/references/#le-breton-szustakowski-and-piraud), §§3.1, 4.1). It returns the positive-length H₀ and H₁
intervals and the essential H₀ interval. The two constructions differ where
pixels touch only at a corner:

```js
import { load, cubicalPersistence } from '@topolab/tda';

await load();

// Two pixels at 0 on a diagonal.
const image = { values: Float64Array.of(0, 9, 9, 0), shape: [2, 2] };
// T: the two closed pixels share a corner, one component from 0.
console.log(Array.from(cubicalPersistence(image).pairs[0]));                      // [0, Infinity]
// V: the two vertices at 0 are joined only by edges at 9.
console.log(Array.from(cubicalPersistence(image, { construction: 'V' }).pairs[0])); // [0, 9, 0, Infinity]
```

This implementation follows the primal/dual union-find construction ([31](https://topolab.ai/tda/docs/references/#le-breton-szustakowski-and-piraud)).
The V-construction covers 2D images only (another shape is a
`RangeError`); it does not implement the paper's 3D algorithm or its
lookup-table optimizations.

### Zigzag persistence

Zigzag persistence allows insertions and removals of cells. `insertOp(cell,
boundary, dim, value?)` and `removeOp(cell, value?)` make the operations
(`{ type: 'insert' | 'remove', cell, boundary, dim, value }`), and
`zigzagPersistence(ops)` returns `indexPairs[k]`, the bars of Hₖ on
operation indices (a class exists after operation `birth` and no longer after
operation `death`, `Infinity` when it persists after the last operation), and,
when every operation has a value, `pairs[k]`, the same bars on those values.
The values must be monotone; giving some operations a value and others none is
a `RangeError`. `zigzagPersistence(ops, { minPersistence })` leaves out the
finite bars no longer than `minPersistence`, measured on the values in
`pairs` (with values `indexPairs` keeps every bar) and in operations in
`indexPairs` without values. The JSON ground-truth fixture (`test/ground_truth.json` →
`zigzag_persistence`) is **insert-only**; insertions and removals are covered
by GUDHI's C++ documentation examples (`test/zigzag_ground_truth.test.mjs`), 24
Dionysus 2 sequences (`test/python_zigzag.test.mjs`) and barcodes recorded from
GUDHI (`test/no_gudhi.test.mjs`).

```js
import { load, insertOp, removeOp, zigzagPersistence } from '@topolab/tda';

await load();

const ops = [
  insertOp(0, [], 0, 0.0),      // vertex 0 at 0.0
  insertOp(1, [], 0, 0.1),      // vertex 1 at 0.1
  insertOp(2, [0, 1], 1, 0.2),  // the edge {0, 1} at 0.2
  removeOp(2, 0.5)              // the edge goes at 0.5
];

const z = zigzagPersistence(ops);
// Vertex 1's component is destroyed when the edge joins it (operation 2) and created again when the edge goes (operation 3).
console.log(Array.from(z.indexPairs[0]));       // [1, 2, 0, Infinity, 3, Infinity]
console.log(Array.from(z.pairs[0]));            // [0.1, 0.2, 0, Infinity, 0.5, Infinity]
console.log(z.scale, z.coeff);                  // 'value', 2
```

One engine: the FastZigzag conversion ([13](https://topolab.ai/tda/docs/references/#dey-and-hou-2022)) turns the zigzag into one ordinary filtration of a cone,
reduced over Z/2 by persistent cohomology. Z/2 only, no representative
cycles.

### Vineyards

A vineyard follows the classes of a persistence diagram while the values on
one complex change. `vineyard(complex, frames)` takes the complex with its
values at time 0 and one array of values per later frame (frame `m` at time
`m + 1`, one value per simplex in the complex's order); between two frames
every value moves on a straight line. Each class traces a *vine*: its birth
and death are piecewise linear in time, and the result lists every vine as
its breakpoints, the entries `offsets[v] .. offsets[v + 1]` of `times`, `births`,
`deaths`, `birthSimplices` and `deathSimplices` (indices into the complex;
`-1` for the death simplex of an essential class): time 0, every frame, and
every time the pairing switches for that vine. Vines that never leave the
diagonal are left out (`minPersistence` raises that bound).

```js
import { load, vineyard } from '@topolab/tda';

await load();

// Two points joined by an edge at 2. Point [0] moves from 0 to 1, point [1] from 1 to 0.
const complex = { vertices: [0, 1, 0, 1], offsets: [0, 1, 2, 4], filtrations: [0, 1, 2] };
const V = vineyard(complex, [[1, 0, 2]]);

// Two vines in H0: the component destroyed at the edge, then the essential one.
console.log(Array.from(V.dims), Array.from(V.offsets));  // [0, 0], [0, 3, 6]
// The component destroyed at the edge is created at the later point: simplex 1 until the two cross at time 0.5, simplex 0 after.
console.log(Array.from(V.times.subarray(0, 3)));          // [0, 0.5, 1]
console.log(Array.from(V.births.subarray(0, 3)));         // [1, 0.5, 1]
console.log(Array.from(V.deaths.subarray(0, 3)));         // [2, 2, 2]
console.log(Array.from(V.birthSimplices.subarray(0, 3))); // [1, 0, 0]
console.log(V.transpositions, V.switches, V.coeff);       // 1, 1, 2
```

The complex's persistence is computed once, at time 0; after that the
matrix decomposition is repaired each time two simplices adjacent in the
filtration order exchange their places, in time linear in the number of
simplices ([9](https://topolab.ai/tda/docs/references/#cohen-steiner-edelsbrunner-and-morozov-2006)), instead of
being recomputed. `transpositions` counts those exchanges and `switches` the
ones that changed the pairing. At every frame the vines' points with
`death > birth` are the pairs of `persistence` of the complex with that
frame's values (over the same `coeff`), and at a time between two frames those
of the interpolated values. The complex must be closed, and monotone at every
frame; values must be finite. `coeff` takes any prime up to 2^31 − 1 (default
2). Measurements: `benchmarks/vineyards/RESULTS.md`.

`cubicalVineyard(images)` computes the vineyard of a sequence of images or
volumes of the same shape. Each image assigns values to the cells of the
grid's T-construction cubical complex (as built by `cubicalPersistence`);
at image `m`, the vine points with `death > birth` are the pairs of
`cubicalPersistence(images[m])`. `birthCells` and `deathCells` give cell
indices as bitmap positions, numbered as in `cubicalComplex(image).cells`.
Between consecutive images, cell values are interpolated linearly, not pixel
values.

```js
import { load, cubicalVineyard } from '@topolab/tda';

await load();

// Three pixels in a row; the two ends exchange their values.
const V = cubicalVineyard([
  { shape: [3], values: Float64Array.of(0, 5, 1) },
  { shape: [3], values: Float64Array.of(1, 5, 0) }
]);
console.log(Array.from(V.offsets));                       // [0, 3, 6]
console.log(Array.from(V.births.subarray(0, 3)));         // [1, 0.5, 1]
console.log(Array.from(V.deaths.subarray(0, 3)));         // [5, 5, 5]
// Bitmap positions 0 to 6 along the row: the class is created at the vertex between pixels 1 and 2, then at the left end.
console.log(Array.from(V.birthCells.subarray(0, 3)));     // [4, 0, 0]
console.log(Array.from(V.deathCells.subarray(0, 3)));     // [3, 3, 3]
```

`ripsVineyard(clouds)` computes the vineyard of a moving point cloud, where
`clouds[m]` holds the same points in the same order at time `m`. It builds
one complex for all frames: every simplex of dimension up to `maxDim + 1`
(default `maxDim` is 1), assigned in each cloud the length of its longest
edge there. At cloud `m`, the vine points with `death > birth` are the pairs
of `ripsPersistence(clouds[m], { maxDim })`. Between consecutive clouds,
simplex values are interpolated linearly, not point coordinates. The result
includes `complex` (with its values in `clouds[0]`), indexed by
`birthSimplices` and `deathSimplices`. With `maxEdgeLength`, the complex
keeps only simplices whose edges each have length at most `maxEdgeLength` in
at least one cloud (which may differ from edge to edge); vines are exact
while `death` is below `maxEdgeLength`, and a death at or above
`maxEdgeLength` indicates only that the class persists until at least
`maxEdgeLength`.

```js
import { load, ripsVineyard } from '@topolab/tda';

await load();

// A trapezoid stretched: its right corners move right by 1, its bottom side from 1 to 2, its top from 1.1 to 2.1.
// (A square would tie four sides and two diagonals, and a tie can be broken either way.)
const narrow = { coords: Float64Array.of(0, 0, 1, 0, 0.9, 1, -0.2, 1), d: 2 };
const wide = { coords: Float64Array.of(0, 0, 2, 0, 1.9, 1, -0.2, 1), d: 2 };
const V = ripsVineyard([narrow, wide]);

console.log(Array.from(V.dims));                          // [0, 0, 0, 0, 1]
// The loop: created at the longest side, the top, and destroyed at the shorter diagonal.
const [a, b] = [V.offsets[4], V.offsets[5]];
console.log(Array.from(V.births.subarray(a, b)));         // [1.1, 2.1]
console.log(Array.from(V.deaths.subarray(a, b)));         // [1.3453624047073711, 2.1470910553583886]
console.log(V.complex.filtrations.length, V.scale);       // 14, 'edgeLength'
```

All three vineyard functions take `representatives: { times, dims? }`. For each
requested time `t` in `[0, frames − 1]` and each kept vine persisting at `t`
(`death > birth` at `t`, or essential) in `dims` (default: all dimensions), the
result carries `representatives` as flat typed arrays ordered by requested time
then by vine: `times`, `vines`, `dims`, `births`, `deaths`, `offsets`, `cells`
(indices into the input complex for `vineyard`, bitmap positions for
`cubicalVineyard`, indices into `V.complex` for `ripsVineyard`) and
`coefficients` in `(−coeff/2, coeff/2]` (all 1 over Z/2).

```js
import { load, ripsVineyard } from '@topolab/tda';

await load();

// The trapezoid of the example above.
const narrow = { coords: Float64Array.of(0, 0, 1, 0, 0.9, 1, -0.2, 1), d: 2 };
const wide = { coords: Float64Array.of(0, 0, 2, 0, 1.9, 1, -0.2, 1), d: 2 };
const V = ripsVineyard([narrow, wide], { representatives: { times: [0, 1], dims: [1] } });
const R = V.representatives;

console.log(Array.from(R.times), Array.from(R.vines), Array.from(R.dims)); // [0, 1], [4, 4], [1, 1]
const edges = Array.from(R.cells.subarray(R.offsets[0], R.offsets[1]), (i) =>
  Array.from(V.complex.vertices.subarray(V.complex.offsets[i], V.complex.offsets[i + 1]))
);
console.log(edges);                                                       // [[0, 1], [1, 2], [0, 3], [2, 3]]
console.log(Array.from(R.coefficients.subarray(R.offsets[0], R.offsets[1]))); // [1, 1, 1, 1]
```

### Representatives of Rips bars

`ripsPersistence(points, { representatives })` returns the same pairs plus a
representative for every pair in the dimensions you ask for, as
`result.representatives`. The default, `{ kind: 'cycles' }` (or
`representatives: true`), is the cycle the bar stands for: a chain of
simplices on the cloud, the thing to draw (finite bars only).
`{ kind: 'cocycles' }` returns cocycles instead, for every bar, as ripser.py's
`do_cocycles` does. `dims` chooses the dimensions (default: all up to
`maxDim`; `[]` returns none).

```js
import { load, pointCloud, ripsPersistence, materialize } from '@topolab/tda';

await load();

// Eight points near the unit circle, irregular: on a regular octagon the eight sides have one length, and which of
// them comes last (the birth edge, so the order of the cycle and the cocycle) would be the choice of a tie.
const rows = [[1, 0], [0.65, 0.82], [0.05, 1.02], [-0.6, 0.74], [-1.02, 0.11], [-0.73, -0.63], [0.12, -1.04], [0.74, -0.73]];
const points = pointCloud(rows);

const result = ripsPersistence(points, { representatives: { dims: [1] } });
// The representatives are typed arrays; materialize() builds the objects.
const [loop] = materialize(result.representatives);
console.log(loop.dim, loop.pairIndex);          // 1, 0
// The longest side, [5, 6], and the chord [0, 5] that fills the loop: the pair result.pairs[1][0], result.pairs[1][1].
console.log(loop.birth, loop.death);            // 0.9437160589923221, 1.841140950606444
console.log(loop.simplices);                    // [[1, 2], [6, 7], [2, 3], [3, 4], [0, 7], [4, 5], [0, 1], [5, 6]]
console.log(loop.vertices);                     // [0, 1, 2, 3, 4, 5, 6, 7]

const cocycles = ripsPersistence(points, { representatives: { kind: 'cocycles', dims: [1] } });
console.log(materialize(cocycles.representatives)[0].simplices); // [[5, 6], [5, 7], [4, 6]]
```

The eight edges are the octagon itself, in filtration order. Every simplex of
a cycle has diameter at most its `birth`, at least one attains it, and the
chain is a cycle over `Z/coeff` that becomes a boundary at `death`. The
cocycle is the birth edge plus two of the chords: zero on the boundary of every
triangle that enters before the death, so it is a cocycle until then.
Representatives are not unique and these are not the shortest ones; see
`docs/RIPS_REPRESENTATIVES.md`. As typed arrays (`RipsRepresentatives`),
representative `i` stands for pair `pairIndex[i]` of dimension `dims[i]`
(`pairs[dims[i]][2 · pairIndex[i]]` is its birth), its simplices are
`simplexOffsets[i] .. simplexOffsets[i + 1]` (coefficients at the same
positions of `coefficients`), and their vertex ids
`vertices[vertexOffsets[i] .. vertexOffsets[i + 1]]`, `dims[i] + 1` per
simplex.

### Volume-optimal cycles

> **Experimental.** The merge-tree method covers (n−1)-homology on convex
> triangulations in Rⁿ only. It is not general-q volume-optimal cycles and it
> is not HomCloud parity; see `docs/VOLUME_OPTIMAL_CYCLE.md`.

Inverse analysis with volume-optimal cycles. For a finite persistence pair, find a persistent volume with the fewest simplices and return its boundary as the representative cycle.
`volumeOptimalCycles(complex, { dim })` answers for every finite pair of
`H_dim`, `volumeOptimalCycles(complex, { dim, pair: [birth, death] })` for one.

```js
import { load, flatten, materialize, volumeOptimalCycles } from '@topolab/tda';

await load();

// A hollow tetrahedron: the last triangle closes the shell at 3, the solid fills it at 4, so H2 has one bar (3, 4).
const simplices = [
  { vertices: [0], filtration: 0 },
  { vertices: [1], filtration: 0 },
  { vertices: [2], filtration: 0 },
  { vertices: [3], filtration: 0 },
  { vertices: [0, 1], filtration: 1 },
  { vertices: [0, 2], filtration: 1 },
  { vertices: [0, 3], filtration: 1 },
  { vertices: [1, 2], filtration: 1 },
  { vertices: [1, 3], filtration: 1 },
  { vertices: [2, 3], filtration: 1 },
  { vertices: [0, 1, 2], filtration: 2 },
  { vertices: [0, 1, 3], filtration: 2 },
  { vertices: [0, 2, 3], filtration: 2 },
  { vertices: [1, 2, 3], filtration: 3 },
  { vertices: [0, 1, 2, 3], filtration: 4 }
];

// The complex goes in as typed arrays (flatten() a list); the cycles come back as typed arrays, and materialize() builds the objects.
const complex = flatten(simplices);
const [shell] = materialize(volumeOptimalCycles(complex, { dim: 2 }));
console.log(shell.found, shell.dim);            // true, 2
console.log(shell.birth, shell.death);          // 3, 4
console.log(shell.cycleVertices);               // [0, 1, 2, 3]
console.log(shell.cycleSimplices);              // [[0, 1, 2], [0, 1, 3], [0, 2, 3], [1, 2, 3]]
console.log(shell.volumeSimplices);             // [[0, 1, 2, 3]]

// The same answer for one pair you already have from persistence():
const [one] = materialize(volumeOptimalCycles(complex, { dim: 2, pair: [3, 4] }));
console.log(JSON.stringify(one) === JSON.stringify(shell)); // true
```

`cycleSimplices` is the boundary you draw; `volumeSimplices` is what it
encloses. `found` is `false` when the pair has no merge-tree answer, in which
case the lists are empty rather than wrong.

A builder's result goes in as it comes:

```js
import { load, pointCloud, alphaComplex, volumeOptimalCycles, materialize } from '@topolab/tda';

await load();

// A regular tetrahedron: its four faces close a cavity at squared radius 8/3, the solid fills it at 3.
const points = pointCloud([[1, 1, 1], [1, -1, -1], [-1, 1, -1], [-1, -1, 1]]);
const cycles = volumeOptimalCycles(alphaComplex(points), { dim: 2 });
console.log(Array.from(cycles.births), Array.from(cycles.deaths)); // [2.6666666666666665], [3]
// One row of dim + 2 = 4 vertex ids per volume simplex.
console.log(Array.from(cycles.volumeVertices)); // [0, 1, 2, 3]
console.log(materialize(cycles)[0].volumeSimplices); // [[0, 1, 2, 3]]
```

### Commutative ladders (`@topolab/tda/ladder`)

A ladder filtration gives each simplex the column (1..n) at which it enters
the lower row and the column at which it enters the upper row of CL(n) (0 for
never). `decomposeCL4` gives the exact indecomposable decomposition of `H_q`
for n ≤ 4; `intervalApproximation` and `connectedPersistenceDiagram` give the
source-sink interval approximation and the connected persistence diagram for
any n. `ripsThinningModel` builds the ladder of a point cloud and a thinned
copy of it with Rips complexes at given edge lengths. The options are
`{ dim, coeff }`. The engine is its own WebAssembly module with its own
`load()`; see [`docs/LADDER.md`](docs/LADDER.md).

```js
import { pointCloud } from '@topolab/tda';
import { load, ripsThinningModel, decomposeCL4, intervalApproximation, connectedPersistenceDiagram, intervalName } from '@topolab/tda/ladder';

await load();

// Upper row: the octagon; lower row: every other point of it (a square). Rips at four edge lengths.
const s = Math.SQRT1_2; // cos(π/4) = √½, a constant: Math.cos and Math.sin can differ in the last bit between engines
const rows = [[1, 0], [s, s], [0, 1], [-s, s], [-1, 0], [-s, -s], [0, -1], [s, -s]];
const ladder = ripsThinningModel(pointCloud(rows), { keep: rows.map((_, i) => i % 2 === 0), edgeLengths: [0.8, 1.5, 1.9, 2.1] });
console.log(ladder.n, ladder.lower.length);     // 4, 92

// The octagon's loop persists at columns 1 to 2, the square's at 2 to 3, and the inclusion maps one onto the other at column 2.
const d = decomposeCL4(ladder, { dim: 1 });
console.log(d.summands.map((s) => `${s.name} × ${s.multiplicity}`)); // ['[1,2]_2 ⊔ [2,3]_1 × 1']
console.log(d.isIntervalDecomposable);          // true

const a = intervalApproximation(ladder, { dim: 1 });
console.log(a.intervals.filter((iv, i) => a.delta[i] !== 0).map(intervalName)); // ['[1,2]_2 ⊔ [2,3]_1']
const record = connectedPersistenceDiagram(a, { title: 'Octagon and its square', provenance: 'the README example' });
console.log(record.schema, record.lineSegments.length); // 'topolab.cpd.v2', 1
```

### Prepared complexes (`@topolab/tda/experimental`, experimental)

`prepareComplex(complex)` makes the checks `persistence` makes, copies the
complex into the module's memory, and puts it in the documented order with
its facets, once. Each `persistence({ coeff, minPersistence })` on the handle
then runs only the reduction and returns the same arrays, in the same order,
as `persistence(complex, opts)` of the complex as it was when prepared. This
entry point may change or go away in any release; the root entry point is
unchanged and keeps no state.

The handle is the one object in the package that owns native memory:

- Changing the input arrays afterwards does not change the snapshot; a changed
  topology or filtration needs a new handle.
- Every diagram is an independent copy, valid after `dispose()` and
  `unload()`, and can be sent through `postMessage`. The handle cannot: it
  belongs to the module instance of its thread, and another worker prepares
  its own snapshot.
- `dispose()` is idempotent; `persistence` on a disposed handle throws an
  `Error`. `unload()` disposes every outstanding handle, and a later `load()`
  does not revive them. A handle that is never disposed stays allocated
  until `unload()`, so dispose each one.
- Disposal frees the native allocations; the wasm memory's high-water mark
  stays until the module is unloaded.

Preparing and disposing cost a little less than one ordinary call, so a
handle pays from the second query on the same complex. On one quiet Apple M2
Ultra (Node 24.4.0, 11 alternating rounds, 2026-10-14), on a 219-cell and a
59,660-cell complex: preparation and disposal 24.9 us and 7.22 ms, a
`persistence` call 32.4 us and 9.36 ms, a reused query 8.5 us and 2.17 ms;
two queries with preparation and disposal were 1.5x and 1.6x faster than two
`persistence` calls, five 2.4x and 2.6x (the package against itself, not
against another library; measured with `benchmarks/prepared.mjs`).

```js
import { load, flatten } from '@topolab/tda';
import { prepareComplex } from '@topolab/tda/experimental';

await load();

// A hollow triangle: three vertices at 0, edges at 1, 2 and 3.
const complex = flatten([
  { vertices: [0], filtration: 0 }, { vertices: [1], filtration: 0 }, { vertices: [2], filtration: 0 },
  { vertices: [0, 1], filtration: 1 }, { vertices: [1, 2], filtration: 2 }, { vertices: [0, 2], filtration: 3 }
]);
const prepared = prepareComplex(complex);
try {
  console.log(prepared.size, prepared.scale);               // 6, 'value'
  console.log(prepared.persistence().pairs[1]);             // [3, Infinity]
  console.log(prepared.persistence({ coeff: 3 }).coeff);    // 3
  console.log(prepared.persistence({ minPersistence: 1.5 }).pairs[0]); // [0, 2, 0, Infinity]
} finally {
  prepared.dispose();
}
console.log(prepared.disposed);                             // true
```

### Rust persistence core

Zigzag persistence, the persistence reducer for every complex, Rips
persistence, cubical persistence of 2D and 3D grids, the Rips complex,
the flag expansion of the Rips-type ellipsoid, wing and box complexes, the
checks and the documented order of explicit complexes (for `persistence`, and
for the k-fold, full Čech, ellipsoidal Čech and witness builders) and the cells
of cubical complexes run a persistence core written in Rust
(`rust/tda-core`); the diagram distances run its module `distances`, the
code of @topolab/ot. It is linked into
the same WebAssembly module as everything else (`rust/tda-wasm`), so there
is nothing extra to load and no second wasm memory.

```js
import { load, pointCloud, ripsPersistence, cubicalPersistence } from '@topolab/tda';

await load();

const square = pointCloud([[0, 0], [1, 0], [1, 1], [0, 1]]);
const rips = ripsPersistence(square);           // H0 and H1
console.log(rips.pairs.map((p) => Array.from(p))); // [[0, 1, 0, 1, 0, 1, 0, Infinity], [1, 1.4142135623730951]]

const ring = Float64Array.of(
  100, 100, 100, 100, 100,
  100,   0,   0,   0, 100,
  100,   0, 100,   0, 100,
  100,   0,   0,   0, 100,
  100, 100, 100, 100, 100
);
console.log(cubicalPersistence({ values: ring, shape: [5, 5] }).pairs.map((p) => Array.from(p))); // [[0, Infinity], [0, 100], []]
```

| Function | Input | Diagram |
|---|---|---|
| `ripsPersistence(points, { maxDim, maxEdgeLength, coeff })` | point cloud `{ coords, d }` | H0 to H`maxDim` |
| `ripsPersistence({ distances }, { maxDim, maxEdgeLength, coeff })` | `n × n`, row-major; only the strict lower triangle is read; `Infinity` = no edge | H0 to H`maxDim` |
| `cubicalPersistence({ values, shape: [h, w] })` | image; values on pixels (T) | H0, H1 (H2 empty) |
| `cubicalPersistence({ values, shape: [h, w] }, { construction: 'V' })` | image; values on vertices (V, lower star) | H0, H1 (H2 empty) |
| `cubicalPersistence({ values, shape: [d, h, w] }, { coeff })` | volume; T-construction | H0 to H3 (H3 empty) |
| `diagramBottleneck(D, E)`, `diagramWasserstein(D, E, { order })` | one dimension's pairs | a distance and a matching |

Rips: `maxEdgeLength` is a diameter cutoff like GUDHI's `max_edge_length`
(default `Infinity`, which cuts at the enclosing radius, past which every Rips
complex is a cone, so no pair is lost); `maxDim` is at most 9; `coeff` is any
prime up to 2^31 − 1 (default 2). An edge collapse runs before H2 and up, and
for H1 when the plain reduction outgrows its budget: `max(2^20, 2m)` entries
in one column (m edges) on low-dimensional data such as a noisy circle,
128 MiB otherwise. The diagram does not depend on it. Representatives are
computed on the uncollapsed filtration; past a working column of 256 MiB,
cocycles are refused (a `RangeError`, `input too large:`) and cycles are
computed on the collapsed filtration instead.

Diagrams are off-diagonal only and equal, value for value, to what the
engine's GUDHI paths returned before the routing: Rips to GUDHI's
`Rips_complex` + persistence on dimensions `0..maxDim` (with simplices up to
dimension `maxDim + 1`), cubical to GUDHI's bitmap at the same coefficient
field (2D diagrams and H0, H2 of volumes are the same over every field; the
field changes H1 of volumes only). Rips distances are computed in double
precision in GUDHI's order. Within a dimension the pairs come in the engine's
order, not GUDHI's. `test/engine_routing.test.mjs` checks all of this against
an oracle recorded from the unmodified engine, and `test/rust_core.test.mjs`
against the explicit-complex path in the same build and committed GUDHI /
ripser.py / CubicalRipser fixtures. Speed against other libraries is in
[Speed](#speed).

See [numerical contracts and fresh oracle checks](docs/NUMERICAL_CONTRACTS.md)
for exact simplex pairing, distance units and tolerances, experimental scopes,
convergence evidence, and commands that regenerate references in temporary
directories.

## API Reference

Generated from the JSDoc of `src/index.ts`, `src/ladder.ts` and
`src/experimental.ts` by `npm run docs:api`: edit the JSDoc, not this
section. `npm run docs:api:check` fails when the two disagree, and so does
`test/api_reference.test.mjs`. `npm run docs` builds the TypeDoc pages into
`docs/api/` (not committed).

<!-- BEGIN GENERATED API REFERENCE -->

<!-- Generated by scripts/gen-api-reference.mjs from src/index.ts, src/ladder.ts
     and src/experimental.ts. Do not edit by hand: run `npm run docs:api`. -->

### `@topolab/tda`

| Export | Kind | What it is |
|---|---|---|
| `alphaComplex` | function | The (weighted) alpha complex of points in three dimensions, over their exact regular triangulation: values are squared radii (scale `'squaredRadius'`), and a vertex enters at minus its weight only when the site lies in its own power cell. |
| `AlphaComplexOptions` | interface | Options of `alphaComplex`. |
| `alphaPersistence` | function | Computes the persistent homology of the alpha complex up to dimension 3 in one call, with the same squared-radius range check as `alphaComplex`. |
| `AlphaPersistence` | interface | The result of `alphaPersistence`. |
| `AlphaPersistenceOptions` | interface | Options of `alphaPersistence`. |
| `barcode` | function | The fibered barcode of a presented module: its barcode along each given line of non-negative slope. |
| `Barcode` | interface | The barcode of a module along one line. |
| `bettiCurve` | function | The Betti curves on `grid` (any order, no NaN): `curves[k][i]` is `bettiNumbers(diagram, grid[i])[k]`. |
| `bettiNumbers` | function | The Betti numbers at `t`, read off the diagram: entry `k` is the number of pairs of Hₖ with `birth <= t < death`, an essential class (death `Infinity`) counted at every `t >= birth`, `t = Infinity` included: the rank of Hₖ of the complex of the simplices valued `<= t`. |
| `Bifiltration` | interface | A bifiltered cell complex: cell `k` has dimension `dims[k]` and facets `facets[offsets[k] .. offsets[k + 1]]` (cell indices; none for a vertex). |
| `bifiltrationPresentation` | function | The minimal presentation of the degree-`degree` homology of any bifiltered cell complex, one grade a cell or several, over Z/2. |
| `BifiltrationPresentationOptions` | interface | Options of `bifiltrationPresentation`. |
| `bigradedBetti` | function | The bigraded Betti numbers ξ₀, ξ₁, ξ₂ of a presented module (the grades of the generators, the relations and the relations among relations, with multiplicity) and its Hilbert function, the dimension of the module at every point of the plane. |
| `BigradedBetti` | interface | The bigraded Betti numbers of a module and its Hilbert function. |
| `BoxExtent` | interface | A box: its lower and its upper corner. |
| `boxFiltration` | function | Box filtration with the point cover, starting with one box per input point. |
| `BoxFiltration` | interface | The box filtration: the complex (vertex `i` is the box grown from point `i`; values exactly the grid `{0, stepSize, …, numSteps · stepSize}`), the grid, the diagnostics and, on request, the grown boxes. |
| `BoxFiltrationDiagnostics` | interface | Numerical diagnostics of the box filtration's expansion engine. |
| `BoxFiltrationOptions` | interface | Options of `boxFiltration`. |
| `boxFiltrationPersistence` | function | The persistence of `boxFiltration`, built and reduced in one call: homology up to `maxSimplexDim`. |
| `BoxFiltrationPersistenceOptions` | interface | Options of `boxFiltrationPersistence`. |
| `BuilderPersistence` | interface | The result of a builder's `…Persistence` function: the diagram, and with `complex: true` the complex it was computed from. |
| `BuilderPersistenceOptions` | interface | Options every builder's `…Persistence` function takes beside the builder's own. |
| `CapacityDetails` | interface | The input record gives sizes and element counts. |
| `CapacityError` | interface | A WebAssembly memory refusal; the next call needs no load(). |
| `cechComplex` | function | The Čech complex of a point cloud (at least 2 points): every vertex set whose smallest enclosing ball has radius `<= maxRadius`, up to `maxSimplexDim`, valued by that radius (exact geometry; scale `'radius'`). |
| `CechComplexOptions` | interface | Options of `cechComplex`. |
| `cechPersistence` | function | The persistence of the Čech complex of a point cloud (`cechComplex`), built and reduced in one call. |
| `CechPersistenceOptions` | interface | Options of `cechPersistence`. |
| `chromaticAlphaComplex` | function | The chromatic Delaunay mosaic in 2D or 3D, filtered by squared empty-stack radius [10](https://topolab.ai/tda/docs/references/#cultrera-di-montesano-et-al). |
| `ChromaticAlphaComplexOptions` | interface | Options of the chromatic alpha construction. |
| `ChromaticAlphaLayers` | interface | The shared chromatic alpha complex and its initial-colour subcomplexes. |
| `ChromaticAlphaLayersOptions` | interface | Options for the initial-colour subcomplexes of `chromaticAlphaComplex`. |
| `chromaticSubcomplexIndices` | function | Return global simplex indices of the chromatic subcomplex induced by the selected colours, in filtration order. |
| `coarsenPresentation` | function | The minimal presentation of the module coarsened onto a grid, as RIVET coarsens with `--xbins` and `--ybins`: `xbins` values evenly spaced over `xRange`, the last at its end (`lo + k (hi − lo) / xbins`, `k = 1 … xbins`), the same for `y`, and every grade rounded up to the grid. |
| `CoarsenPresentationOptions` | interface | Options of `coarsenPresentation`. |
| `Complex` | interface | A filtered simplicial complex as three typed arrays (CSR): simplex `i` is `vertices[offsets[i] .. offsets[i + 1])`, its vertex ids in increasing order, entered at `filtrations[i]`. |
| `ComplexLike` | interface | What the functions that take a complex accept: a `Complex`, or the same three arrays as number arrays (converted, with integer checks), with or without `scale`. |
| `ComplexWithOptionalProjection` | interface | The complex of `alphaComplex` or `delaunayCechComplex`. |
| `coupledAlphaComplex` | function | Construct coupled alpha in 2D or 3D for subset X and its complement or for X and the entire cloud [37](https://topolab.ai/tda/docs/references/#reani-and-bobrowski-2021). |
| `CoupledAlphaComplexOptions` | interface | Options of `coupledAlphaComplex`. |
| `cubicalComplex` | function | Every cell of the cubical complex of an image or a volume, T-construction (each value on a top-dimensional cell, every lower cell at the smallest value of the top cells containing it), by the Rust core: the cells, values and order of GUDHI's `Bitmap_cubical_complex`. |
| `CubicalComplex` | interface | Every cell of a T-construction cubical complex, in the order (value, then cell dimension, then bitmap position). |
| `cubicalPersistence` | function | The sublevel-set persistence diagram of an image or a volume, homology up to the number of axes. 2-D and 3-D grids run the Rust core (union-find with Alexander duality; H₁ of volumes by a cohomology reduction over `Z/coeff`); other grids (up to 16 axes) run the Rust core's reducer over its cells. |
| `CubicalPersistenceOptions` | interface | Options of `cubicalPersistence`. |
| `cubicalVineyard` | function | Compute the persistence vineyard of a sequence of images or volumes of the same shape, following the classes of the sublevel-set persistence diagram (T-construction, as in `cubicalPersistence`) across frames over `Z/coeff`. |
| `CubicalVineyard` | interface | Persistence vineyard of a sequence of images or volumes (`cubicalVineyard`), stored as typed arrays. |
| `degreeRipsPresentation` | function | The minimal presentation of the degree-`degree` homology of the degree-Rips bifiltration of a point cloud or a distance matrix: at `(−k, r)`, the Rips complex at scale `r` on the points with at least `k` other points within `r`. |
| `DegreeRipsPresentationOptions` | interface | Options of `degreeRipsPresentation`. |
| `delaunayCechComplex` | function | The Delaunay–Čech complex of points in dimension 1, 2 or 3: every face of the Delaunay triangulation, valued by the radius of the smallest ball enclosing its vertices (for a simplex of both complexes the value `cechComplex` gives it, bit for bit; scale `'radius'`). |
| `DelaunayCechComplexOptions` | interface | Options of `delaunayCechComplex`. |
| `Diagram` | interface | A persistence diagram. |
| `diagramBottleneck` | function | The exact bottleneck distance (L∞ ground metric) between two persistence diagrams of one homology dimension, with an optimal matching. |
| `DiagramMatching` | interface | Result of the diagram distances. |
| `diagramWasserstein` | function | The exact Wasserstein distance of order `order` between two persistence diagrams of one homology dimension, each a flat `[birth, death, …]` array. |
| `DiagramWassersteinOptions` | interface | Options of `diagramWasserstein`. |
| `DistanceMatrix` | interface | A dense `n × n` distance matrix, row-major; only the strict lower triangle (`distances[i·n + j]`, `i > j`) is read, and no entry may be NaN or negative. |
| `ellipsoidalCechComplex` | function | The ellipsoidal Čech complex, a nerve ([22](https://topolab.ai/tda/docs/references/#giunti-hill-and-ye)): the ellipsoids of `ripsTypeEllipsoidComplex`, but a simplex enters only when the ellipsoids of all its vertices share a point, at the smallest radius at which they do (scale `'radius'`). |
| `EllipsoidalCechComplexOptions` | interface | Options of `ellipsoidalCechComplex`. |
| `ellipsoidalCechPersistence` | function | The persistence of `ellipsoidalCechComplex`, built and reduced in one call: homology up to `maxSimplexDim`. |
| `EllipsoidalCechPersistenceOptions` | interface | Options of `ellipsoidalCechPersistence`. |
| `EllipsoidAxes` | type | The semi-axes of the ellipsoids: a tangent-to-normal ratio `q >= 1` ([7](https://topolab.ai/tda/docs/references/#canova-et-al), §2.1), where the `d − 1` tangent semi-axes have length 1 and the normal one `1/q`, or `'pca'`, the semi-axes from the normalized local singular values with a 1e-4 floor (the paper's Appendix 8.1). |
| `EllipsoidGeometry` | interface | The ellipsoid fitted at one point, for drawing. |
| `EllipsoidOptions` | interface | Options of `ellipsoids`, shared by the ellipsoid complexes. |
| `ellipsoids` | function | The ellipsoids the two ellipsoid complexes fit at every point (the same fitting, so a drawing matches the complex), for renderers that draw them. |
| `Firep` | interface | A chain complex of free bigraded modules `C2 → C1 → C0` over Z/2, RIVET's free implicit representation (FIRep): the module it presents is the homology at `C1`. |
| `FirepMatrix` | interface | One map of a `Firep`: a column per generator of its source, with that generator's grade and the indices of its non-zero rows. |
| `firepPresentation` | function | The minimal presentation of the homology of a chain complex of free bigraded modules at its middle (RIVET's FIRep input), over Z/2. |
| `FirepPresentationOptions` | interface | Options of `firepPresentation`. |
| `flatten` | function | A `{ vertices, filtration }[]` list as a `Complex` (same order of the simplices, each simplex's vertices sorted increasing), on `scale` (default `'value'`): the inverse of `materialize` on a complex, for handing object lists to the functions that take a complex. |
| `functionRipsPresentation` | function | The minimal presentation of the degree-`degree` homology of the function-Rips bifiltration of a point cloud or a distance matrix: the simplex on a set of points is present at `(a, r)` when every point has function value `<= a` and every pair is at distance `<= r`. |
| `FunctionRipsPresentationOptions` | interface | Options of `functionRipsPresentation`. |
| `Grid` | interface | An image or a volume: `values` row-major in NumPy's order, the last axis fastest. |
| `ImageBounds` | interface | The region of the (birth, persistence) plane a persistence image covers. |
| `insertOp` | function | Insert cell `cell` of dimension `dim` with faces `boundary`, at `value` if given. |
| `InsertOp` | interface | An insertion of a cell into a zigzag (made by `insertOp`). |
| `isLoaded` | function | Whether the module is loaded (a `load` has resolved and no `unload` followed). |
| `load` | function | Load the module. |
| `LoadSource` | type | Where `load` reads a module from: a URL (or its string; in Node the string must be an absolute URL, such as a `file:` URL) or request, a fetch `Response` (or a promise of one), the bytes (an `ArrayBuffer`, or any view of one: a typed array, a Node `Buffer` or a `DataView`), or a compiled `WebAssembly.Module`. |
| `materialize` | function | Objects from typed arrays, built only when asked for, for drawing small results: a complex as `{ vertices, filtration }[]` (same order, same vertex order); volume-optimal cycles as `VolumeOptimalCycle`[]; Rips representatives as `RipsRepresentative`[]. |
| `orderKDelaunayMosaic` | function | The order-k Delaunay mosaic of unweighted points in three dimensions, filtered by the squared radius function (scale `'squaredRadius'`), homotopy equivalent at each radius to the k-fold cover ([16](https://topolab.ai/tda/docs/references/#edelsbrunner-and-osang-2018)). |
| `OrderKDelaunayMosaic` | interface | The order-k Delaunay mosaic: the complex, the k-subset of the input each vertex stands for, and the diagnostics. |
| `OrderKDelaunayMosaicDiagnostics` | interface | Numerical diagnostics of the order-k Delaunay mosaic builder. |
| `OrderKDelaunayMosaicOptions` | interface | Options of `orderKDelaunayMosaic`. |
| `orderKDelaunayMosaicPersistence` | function | The persistence of `orderKDelaunayMosaic`, built and reduced in one call: homology up to `maxSimplexDim`. |
| `OrderKDelaunayMosaicPersistenceOptions` | interface | Options of `orderKDelaunayMosaicPersistence`. |
| `PackedZigzag` | interface | Packed zigzag operations, without one JavaScript object per operation. |
| `parseRivetInput` | function | Reads the text of a RIVET input data file into plain data, as `RivetInput`. |
| `persistence` | function | The persistence diagram of a filtered simplicial complex: one a builder returned, or one the caller builds as `{ vertices, offsets, filtrations }` (`scale` is read when present, `'value'` otherwise). |
| `persistenceImage` | function | The persistence image of one dimension's pairs ([1](https://topolab.ai/tda/docs/references/#adams-et-al-2017)): each finite pair with `death > birth` adds `persistence^weightPower` times the normalized Gaussian integral over the pixel. |
| `PersistenceImage` | interface | A persistence image: the pixel values row-major, `shape: [rows, columns]`, and the region covered. |
| `PersistenceImageOptions` | interface | Options of `persistenceImage`. |
| `persistenceLandscape` | function | The persistence landscape of one dimension's pairs `[birth, death, …]`: `λ_k(t)` is the k-th largest of `max(0, min(t − birth, death − t))` over the finite pairs, counted with multiplicity (0 when fewer than k pairs hold `t` strictly inside). |
| `PersistenceLandscapeOptions` | interface | Options of `persistenceLandscape`. |
| `PersistenceOptions` | interface | Options of `persistence`. |
| `pointCloud` | function | A point cloud from one array of coordinates per point. |
| `PointCloud` | interface | A point cloud: `n` points of `d` coordinates, row-major (`coords[i·d + c]`). |
| `Presentation` | interface | A minimal presentation of a two-parameter persistence module: generators and relations with grades `(x, y)`, and each relation as a sum of generators. |
| `ProjectionInfo` | interface | What `relativeProjectionTolerance` did to a cloud: it was projected onto its least-squares line (`rank` 1) or plane (`rank` 2), and no point moved farther than `maxDistance` (input units, computed in double). |
| `removeOp` | function | Remove cell `cell`, at `value` if given. |
| `RemoveOp` | interface | A removal of a cell from a zigzag (made by `removeOp`). |
| `RepresentativesOptions` | interface | Which representatives `ripsPersistence` returns, and of which dimensions. |
| `ripsComplex` | function | The Vietoris–Rips complex of a point cloud or of a distance matrix: every point a vertex at 0, every pair at distance `<= maxEdgeLength` an edge at that distance, every clique of up to `maxSimplexDim + 1` points a simplex at its longest edge. |
| `RipsComplexOptions` | interface | Options of `ripsComplex`. |
| `ripsPersistence` | function | The Vietoris–Rips persistence diagram of a point cloud or of a distance matrix, H₀ up to dimension `maxDim`, by the Rust core without building the complex (persistent cohomology with clearing, implicit coboundaries and apparent pairs, after Ripser ([3](https://topolab.ai/tda/docs/references/#bauer-2021)); an edge collapse before H₂ and up). |
| `RipsPersistence` | interface | A Rips diagram, with the representatives when asked for. |
| `RipsPersistenceOptions` | interface | Options of `ripsPersistence`. |
| `RipsRepresentative` | interface | One representative of a Rips pair as an object (what `materialize` builds from `RipsRepresentatives`). |
| `RipsRepresentatives` | interface | The representatives of the pairs of a Rips diagram, as typed arrays (`materialize()` builds the objects). |
| `ripsTypeEllipsoidComplex` | function | The Rips-type ellipsoid complex of points in two or three dimensions ([7](https://topolab.ai/tda/docs/references/#canova-et-al)): each point gets an ellipsoid from a local PCA frame, an edge appears when two ellipsoids first touch, and higher simplices come from flag expansion. |
| `RipsTypeEllipsoidComplexOptions` | interface | Options of `ripsTypeEllipsoidComplex`. |
| `ripsTypeEllipsoidPersistence` | function | The persistence of `ripsTypeEllipsoidComplex`, built and reduced in one call: homology up to `maxSimplexDim`. |
| `RipsTypeEllipsoidPersistenceOptions` | interface | Options of `ripsTypeEllipsoidPersistence`. |
| `ripsVineyard` | function | Compute the persistence vineyard of a moving point cloud, following the classes of the Vietoris–Rips persistence diagram across frames over `Z/coeff`. |
| `RipsVineyard` | interface | Result of `ripsVineyard`: the vineyard and its shared complex. |
| `RipsVineyardOptions` | interface | Options for `ripsVineyard`. |
| `RivetInput` | interface | One RIVET input data file as plain data. |
| `rivetPresentation` | function | The minimal presentation of the module the RIVET input file `text` describes, in degree `degree` or the file's `--homology`, built as RIVET 1.1 builds it (by the Rust crate's `rivet_presentation`): |
| `RivetPresentationOptions` | interface | Options of `rivetPresentation`. |
| `Scale` | type | The quantity a filtration's values measure, carried by every complex and diagram. |
| `Simplex` | interface | One simplex as an object (what `materialize` builds from a `Complex`). |
| `SliceLine` | type | A line of non-negative slope: through `point`, along `direction` (both coordinates non-negative, not both zero) or at `angle` degrees from the first axis (0 to 90). |
| `unload` | function | Drop the module, so that its memory (which wasm never shrinks) can be reclaimed once nothing else refers to it. |
| `Vec` | type | Weights, matrices and values: a `Float64Array`, or an array of numbers (converted). |
| `version` | function | The package version the loaded module was built as (equal to the package's). |
| `vineyard` | function | The persistence vineyard of a filtered simplicial complex whose values change: `complex.filtrations` are the values at time 0, and `frames[m]` (one value per simplex, in the complex's order) those at time `m + 1`. |
| `Vineyard` | interface | The vines of a homotopy, as typed arrays. |
| `VineyardOptions` | interface | Options of `vineyard` and `cubicalVineyard`. |
| `VineyardRepresentatives` | interface | Representative cycles of a vineyard at requested times, as typed arrays. |
| `VineyardRepresentativesOptions` | interface | Which representative cycles a vineyard function returns. |
| `VolumeOptimalCycle` | interface | One volume-optimal cycle as an object (what `materialize` builds from `VolumeOptimalCycles`). |
| `volumeOptimalCycles` | function | Experimental: volume-optimal cycles in dimension `dim`, by the merge-tree / Alexander-duality method ([35](https://topolab.ai/tda/docs/references/#obayashi-2018), §5). |
| `VolumeOptimalCycles` | interface | Volume-optimal cycles as typed arrays (`materialize()` builds the objects). |
| `VolumeOptimalCyclesOptions` | interface | Options of `volumeOptimalCycles`. |
| `wingComplex` | function | The (q, θ)-wing complex at scale ε of a planar point cloud, a flag complex (not a nerve) ([39](https://topolab.ai/tda/docs/references/#weng-and-zhao-2026)). |
| `WingComplexOptions` | interface | Options of `wingComplex`. |
| `WingGeometry` | interface | One wing of the wing complex, for drawing; the same normals the complex uses, so a drawing matches the diagram. |
| `WingNormalSource` | type | How the unit normal α a wing was built from was obtained: `'supplied'` (the caller's, normalised), `'osculating'` (an osculating-circle fit on the k nearest neighbours ([39](https://topolab.ai/tda/docs/references/#weng-and-zhao-2026), Eq. 3.1)), `'tangent'` (the fit was singular or its radius exceeded 1e6 times the local scale, so the 90° rotation of the PCA tangent pointing away from the neighbourhood centroid), or `'isolated'` (no neighbours: `+e_x`, a placeholder). |
| `WingOptions` | interface | Options of `wings`, shared by the wing complex. |
| `wingPersistence` | function | The persistence of `wingComplex`, built and reduced in one call: homology up to `maxSimplexDim`. |
| `WingPersistenceOptions` | interface | Options of `wingPersistence`. |
| `wings` | function | The wings `wingComplex` builds, for renderers that draw them. |
| `witnessComplex` | function | The Euclidean (relaxed weak) witness complex of a point cloud ([11](https://topolab.ai/tda/docs/references/#de-silva-and-carlsson-2004)), relaxed as in ([6](https://topolab.ai/tda/docs/references/#boissonnat-guibas-and-oudot-2009)), on squared distances: a set of landmarks is a simplex at the smallest `a <= maxAlphaSquare` at which it and its faces are a-witnessed, a witness w a-witnessing it when its squared distance to the farthest of them is at most `a` more than its squared distance to the nearest other landmark (scale `'alphaSquare'`). |
| `WitnessComplexOptions` | interface | Options of `witnessComplex`. |
| `ZigzagOp` | type | One operation of a zigzag. |
| `zigzagPersistence` | function | Zigzag persistence of a sequence of insertions and removals of cells, by the FastZigzag conversion ([13](https://topolab.ai/tda/docs/references/#dey-and-hou-2022)): the zigzag becomes one ordinary filtration of the cone over a non-repetitive copy of it, reduced over Z/2 and read back as zigzag intervals. |
| `ZigzagPersistence` | interface | The diagram of a zigzag. |
| `ZigzagPersistenceOptions` | interface | Options of `zigzagPersistence`. |

#### Loading (`@topolab/tda`)

One module per thread: `load()` once, then plain calls. Every function that needs the module throws an `Error` until `load()` resolves; `pointCloud`, `materialize`, `flatten`, `insertOp` and `removeOp` are pure TypeScript and need none.

##### `load(source?)`

```typescript
load(source?: LoadSource): Promise<void>
```

Load the module. Without `source` it is read from `tda.wasm` next to the package's code (`@topolab/tda/tda.wasm`): from the file in Node, by `fetch` in a browser, where bundlers that understand `new URL(…, import.meta.url)` resolve it. Nothing is written to `globalThis`.

Once the module is loaded, `load` returns the same resolved promise and ignores `source`. While a load is in progress, a call with the same `source` (the same value, or none both times) shares that load and its outcome. A call with another `source` waits for the load in progress: if it succeeds, the call resolves too, without using its own `source` (the module is loaded once); if it fails, the call does not share that failure but loads from its own `source`. Two loads never instantiate at once. A failed load is not kept, so a later call can retry with a corrected source; `unload` rejects every load in progress.

##### `unload()`

```typescript
unload(): void
```

Drop the module, so that its memory (which wasm never shrinks) can be reclaimed once nothing else refers to it. Results already returned are copies and stay valid. Functions that need the module throw until `load` is called again; a load in progress rejects.

##### `isLoaded()`

```typescript
isLoaded(): boolean
```

Whether the module is loaded (a `load` has resolved and no `unload` followed).

##### `version()`

```typescript
version(): string
```

The package version the loaded module was built as (equal to the package's).

#### Point clouds and objects (`@topolab/tda`)

##### `pointCloud(rows)`

```typescript
pointCloud(rows: ArrayLike<ArrayLike<number>>): PointCloud
```

A point cloud from one array of coordinates per point. Every row must have the same positive length `d`, and every coordinate must be a number (a string, `null` or a hole is a `TypeError`).

##### `materialize(complex)`

```typescript
materialize(complex: ComplexLike): Simplex[]
materialize(cycles: VolumeOptimalCycles): VolumeOptimalCycle[]
materialize(representatives: RipsRepresentatives): RipsRepresentative[]
```

Objects from typed arrays, built only when asked for, for drawing small results: a complex as `{ vertices, filtration }[]` (same order, same vertex order); volume-optimal cycles as `VolumeOptimalCycle`[]; Rips representatives as `RipsRepresentative`[].

A complex's arrays are checked as `persistence` checks them: an entry that is not a number is a `TypeError` naming it (`complex.vertices[1]`), and `offsets` that do not frame `vertices` (one offset per simplex plus one, from 0 to `vertices.length`, increasing) are a `RangeError`. Closure and monotonicity are not checked.

##### `flatten(simplices, scale?)`

```typescript
flatten(simplices: Simplex[], scale?: Scale): Complex
```

A `{ vertices, filtration }[]` list as a `Complex` (same order of the simplices, each simplex's vertices sorted increasing), on `scale` (default `'value'`): the inverse of `materialize` on a complex, for handing object lists to the functions that take a complex. Vertex ids must be integers that fit 32 bits, distinct within a simplex, and values numbers; anything else is refused rather than truncated.

#### Complexes (`@topolab/tda`)

Each returns a filtered complex as typed arrays with the scale its values measure (`Complex`), simplices in the documented order: value, then dimension, then lexicographic on the increasing vertex lists, each simplex listing its vertices in increasing order. Read the scale before comparing values across builders.

##### `ripsComplex(points, opts)`

```typescript
ripsComplex(points: PointCloud | DistanceMatrix, opts: RipsComplexOptions): Complex
```

The Vietoris–Rips complex of a point cloud or of a distance matrix: every point a vertex at 0, every pair at distance `<= maxEdgeLength` an edge at that distance, every clique of up to `maxSimplexDim + 1` points a simplex at its longest edge. Built by the Rust core (clique enumeration over a sorted neighbour graph); distances in double precision in GUDHI's order, so the values are GUDHI's `Rips_complex`'s, bit for bit. A distance matrix is read in its strict lower triangle, as GUDHI reads it; none of its entries may be NaN or negative (`Infinity` is an absent edge). A point cloud with two points whose squared distance overflows double precision is refused (a `RangeError`: rescale it), and so is an input with both `coords` and `distances`. Complexes above 2^25 simplices are refused (a `RangeError` whose message starts with `input too large:`). Values on the `'edgeLength'` scale.

Options (`RipsComplexOptions`):

- `maxEdgeLength: number` — Largest edge kept, positive (`Infinity` keeps every pair). Required.
- `maxSimplexDim?: number` — Largest simplex dimension, a non-negative integer. Default 3.

##### `cechComplex(points, opts)`

```typescript
cechComplex(points: PointCloud, opts: CechComplexOptions): Complex
```

The Čech complex of a point cloud (at least 2 points): every vertex set whose smallest enclosing ball has radius `<= maxRadius`, up to `maxSimplexDim`, valued by that radius (exact geometry; scale `'radius'`). It grows combinatorially; `cechPersistence` computes its diagram below `maxSimplexDim` on the Delaunay–Čech complex for points in dimensions 1 to 3. The output is a filtration `persistence` accepts: where the input's ties are not exact in double precision, rounding can put a face a few ulps above a coface, and the builder raises such a coface to its faces' values (a face is never lowered).

Complexes above 2^25 simplices are refused while they are built (a `RangeError` whose message starts with `input too large:`). The builder keeps the smallest enclosing ball of every simplex below `maxSimplexDim` for its cofaces, so memory can run out first (`TOO_LARGE`).

If a nonzero radius rounds to zero or a radius overflows, a `RangeError` is raised. Rescale the points and the cutoff by the same factor.

Options (`CechComplexOptions`):

- `maxRadius: number` — Largest radius of a smallest enclosing ball, positive (`Infinity` allowed). Required.
- `maxSimplexDim?: number` — Largest simplex dimension, a non-negative integer. Default 3.

##### `delaunayCechComplex(points, opts)`

```typescript
delaunayCechComplex(points: PointCloud, opts: DelaunayCechComplexOptions): ComplexWithOptionalProjection
```

The Delaunay–Čech complex of points in dimension 1, 2 or 3: every face of the Delaunay triangulation, valued by the radius of the smallest ball enclosing its vertices (for a simplex of both complexes the value `cechComplex` gives it, bit for bit; scale `'radius'`). Its diagram agrees with the full Čech diagram below `maxSimplexDim`. Repeated points keep their first copy. Cospherical points are triangulated by exact predicates with a symbolic perturbation of fixed priority, so the complex is a pure function of the input.

If a nonzero radius rounds to zero or a radius overflows, a `RangeError` is raised. Rescale the points and the cutoff by the same factor.

Options (`DelaunayCechComplexOptions`):

- `maxRadius: number` — Largest enclosing-ball radius kept, positive (`Infinity` keeps the whole triangulation). Required.
- `maxSimplexDim?: number` — Largest simplex dimension, a non-negative integer. Default 3 (the triangulation has none above the point dimension).
- `relativeProjectionTolerance?: number` — Opt-in flattening, a finite number `>= 0`; default off. A cloud in 2 or 3 dimensions of full exact affine rank whose least-squares line (tried first) or plane moves no point farther than `relativeProjectionTolerance` times its extent (the largest distance from the centroid) is projected onto it, and the result is the exact Delaunay–Čech complex of the projected points, with `projectionInfo`. Exactly flat input is never changed.

##### `alphaComplex(points, opts?)`

```typescript
alphaComplex(points: PointCloud, opts?: AlphaComplexOptions): ComplexWithOptionalProjection
```

The (weighted) alpha complex of points in three dimensions, over their exact regular triangulation: values are squared radii (scale `'squaredRadius'`), and a vertex enters at minus its weight only when the site lies in its own power cell. Of the points at one position the heaviest is the vertex (the smallest index on a tie); the others are hidden, as are points whose power cell is empty. Without a cutoff, near-degenerate input can end with astronomically large values for the last tetrahedra, genuine values but rarely wanted; the filtration is monotone, so a cutoff leaves a closed complex.

If a nonzero squared radius rounds to zero or a squared radius overflows, a `RangeError` is raised. Rescale the points by a factor and the weights and cutoff by its square.

Options (`AlphaComplexOptions`):

- `weights?: Float64Array<ArrayBufferLike> | number[]` — The weight of each point, a squared radius (finite, non-negative): the regular triangulation's weight, not a coordinate. Default: all 0, the unweighted alpha complex.
- `maxSquaredRadius?: number` — Drop the simplices valued above this squared radius, positive (`Infinity` keeps all). Default `Infinity`.
- `relativeProjectionTolerance?: number` — Opt-in flattening, a finite number `>= 0`; default off. A cloud of full exact affine rank whose least-squares line (tried first) or plane moves no point farther than `relativeProjectionTolerance` times its extent (the largest distance from the centroid) is projected onto it, and the result is the exact (weighted) alpha complex of the projected points, weights unchanged, with `projectionInfo`. Exactly flat input is never changed.

##### `chromaticAlphaComplex(points, opts)`

```typescript
chromaticAlphaComplex(points: PointCloud, opts: ChromaticAlphaLayersOptions): ChromaticAlphaLayers
chromaticAlphaComplex(points: PointCloud, opts: ChromaticAlphaComplexOptions): Complex
```

The chromatic Delaunay mosaic in 2D or 3D, filtered by squared empty-stack radius [10](https://topolab.ai/tda/docs/references/#cultrera-di-montesano-et-al). Omit `maxSimplexDim` for the full complex. With `layers: n`, each colour gives the first layer containing its point. The result includes the complex and n rows of simplex indices. Row j uses colours 0 through j. Inclusions preserve indices.

Throws `RangeError` unless there is one unsigned integer colour per point, with at most four nonempty colours in 2D or three in 3D. When supplied, `layers` must be a positive integer and every label must be less than `layers`. Non-numeric labels raise `TypeError`.

Options (`ChromaticAlphaLayersOptions`):

- `layers: number` — Number of layers, including layers with no new points. Each colour is the first layer containing its point, starting at zero.
- `colors: ArrayLike<number>` — One unsigned integer colour label per input point.
- `maxSquaredRadius?: number` — Inclusive squared-radius cutoff. Defaults to infinity.
- `maxSimplexDim?: number` — Largest output simplex dimension. Defaults to the full complex.

##### `chromaticSubcomplexIndices(complex, colors, subset)`

```typescript
chromaticSubcomplexIndices(complex: Complex, colors: ArrayLike<number>, subset: ArrayLike<number>): Uint32Array<ArrayBufferLike>
```

Return global simplex indices of the chromatic subcomplex induced by the selected colours, in filtration order. Throws `RangeError` if any vertex lacks a colour.

##### `coupledAlphaComplex(points, opts)`

```typescript
coupledAlphaComplex(points: PointCloud, opts: CoupledAlphaComplexOptions): Complex
```

Construct coupled alpha in 2D or 3D for subset X and its complement or for X and the entire cloud [37](https://topolab.ai/tda/docs/references/#reani-and-bobrowski-2021). The default is the full complex. Supply one label per point, 0 for X and 1 for its complement. A wrong label count or a value outside {0, 1} raises `RangeError`. Non-numeric labels raise `TypeError`.

Options (`CoupledAlphaComplexOptions`):

- `encoding?: "subset-x-and-complement" | "subset-x-and-all-points"` — Use X and its complement in input order (default), or list X first and then the entire input cloud.
- `colors: ArrayLike<number>` — One unsigned integer colour label per input point.
- `maxSquaredRadius?: number` — Inclusive squared-radius cutoff. Defaults to infinity.
- `maxSimplexDim?: number` — Largest output simplex dimension. Defaults to the full complex.

##### `witnessComplex(points, opts)`

```typescript
witnessComplex(points: PointCloud, opts: WitnessComplexOptions): Complex
```

The Euclidean (relaxed weak) witness complex of a point cloud ([11](https://topolab.ai/tda/docs/references/#de-silva-and-carlsson-2004)), relaxed as in ([6](https://topolab.ai/tda/docs/references/#boissonnat-guibas-and-oudot-2009)), on squared distances: a set of landmarks is a simplex at the smallest `a <= maxAlphaSquare` at which it and its faces are a-witnessed, a witness w a-witnessing it when its squared distance to the farthest of them is at most `a` more than its squared distance to the nearest other landmark (scale `'alphaSquare'`). Landmarks are chosen by deterministic farthest-point sampling; vertex ids index the landmarks in selection order, not the input points. The strong witness complex is not implemented. A cloud with two points whose squared distance overflows double precision is refused (a `RangeError`: rescale it).

Options (`WitnessComplexOptions`):

- `numLandmarks: number` — The number of landmarks, chosen by farthest-point sampling, a positive integer. Required.
- `maxAlphaSquare: number` — The maximum α² (a squared length), non-negative. Required.
- `maxSimplexDim?: number` — Largest simplex dimension, a non-negative integer. Default 3.

##### `orderKDelaunayMosaic(points, opts)`

```typescript
orderKDelaunayMosaic(points: PointCloud, opts: OrderKDelaunayMosaicOptions): OrderKDelaunayMosaic
```

The order-k Delaunay mosaic of unweighted points in three dimensions, filtered by the squared radius function (scale `'squaredRadius'`), homotopy equivalent at each radius to the k-fold cover ([16](https://topolab.ai/tda/docs/references/#edelsbrunner-and-osang-2018)). `k = 1` is the alpha complex. The input must be genuinely three-dimensional and must not repeat a point; exactly cospherical input that makes two order-k sites coincide (an integer grid from `k = 2`) is refused: perturb it. The mosaic is a pure function of the input.

Options (`OrderKDelaunayMosaicOptions`):

- `k: number` — The cover multiplicity, a positive integer (at least `k + 3` points are needed). Required.
- `maxSquaredRadius?: number` — Drop the simplices valued above this squared radius, positive (`Infinity` keeps all). Default `Infinity`.
- `maxSimplexDim?: number` — Largest simplex dimension, a non-negative integer. Default 3 (the mosaic's own dimension).

##### `ripsTypeEllipsoidComplex(points, opts)`

```typescript
ripsTypeEllipsoidComplex(points: PointCloud, opts: RipsTypeEllipsoidComplexOptions): Complex
```

The Rips-type ellipsoid complex of points in two or three dimensions ([7](https://topolab.ai/tda/docs/references/#canova-et-al)): each point gets an ellipsoid from a local PCA frame, an edge appears when two ellipsoids first touch, and higher simplices come from flag expansion. A flag complex, as the paper builds it (Definition 2.2), not a nerve. Values are twice the birth radius, on the 2r scale (`'twiceRadius'`), so `axes: 1` (balls) reproduces `ripsComplex`.

Complexes above 2^25 simplices are refused with a `RangeError` whose message starts with `input too large:`. Without `maxFiltration`, or with one at which the centroid of the points lies in every ellipsoid (every pair is then an edge), the count of every set of at most `maxSimplexDim + 1` points is checked before any pair is solved. Otherwise, when the vertices and edges alone exceed the limit, the pairs stop at the first edge past it; when only the higher cliques do, they are refused while they are enumerated.

If a nonzero edge length rounds to zero or an edge length overflows, a `RangeError` is raised. Rescale the points and the cutoff by the same factor.

Options (`RipsTypeEllipsoidComplexOptions`):

- `maxFiltration?: number` — Drop the simplices valued above this value of 2r (inclusive cutoff), positive (`Infinity` keeps all). Default `Infinity`.
- `maxSimplexDim?: number` — Largest simplex dimension, a non-negative integer. Default 2.
- `neighbors: number` — Use the k nearest points including the centre, capped at the sample size. Choose a fixed tangent-to-normal axis ratio q ≥ 1 or estimate relative axis lengths by PCA. Rust calls neighbors neighborhood_size and uses axes_mode with axes_ratio for a fixed ratio.
- `axes: EllipsoidAxes` — The semi-axes: a ratio `>= 1` or `'pca'`. Required.

##### `ellipsoidalCechComplex(points, opts)`

```typescript
ellipsoidalCechComplex(points: PointCloud, opts: EllipsoidalCechComplexOptions): Complex
```

The ellipsoidal Čech complex, a nerve ([22](https://topolab.ai/tda/docs/references/#giunti-hill-and-ye)): the ellipsoids of `ripsTypeEllipsoidComplex`, but a simplex enters only when the ellipsoids of all its vertices share a point, at the smallest radius at which they do (scale `'radius'`). The ellipsoids are convex, so the cover is good and the nerve lemma applies: its persistence is the persistence of the growing union of ellipsoids. It is a subcomplex of `ripsTypeEllipsoidComplex` on the same input, each shared simplex entering no earlier here (at half the value, on the radius scale), and `axes: 1` reproduces `cechComplex`, simplex for simplex, with values equal to within a few ulps (measured to 1.8e-16 in 2D and 3.0e-16 in 3D).

Complexes above 2^25 simplices are refused while they are built (a `RangeError` whose message starts with `input too large:`). Without `maxRadius`, or with one at which the centroid of the points lies in every ellipsoid, the complex is every set of at most `maxSimplexDim + 1` points, and that count is checked before anything is solved.

If a nonzero radius rounds to zero or a radius overflows, a `RangeError` is raised. Rescale the points and the cutoff by the same factor.

Options (`EllipsoidalCechComplexOptions`):

- `maxRadius?: number` — Drop the simplices valued above this radius, positive (`Infinity` keeps all). Default `Infinity`; without one every triple reaches the solver, so pass one.
- `maxSimplexDim?: number` — Largest simplex dimension, a non-negative integer. Default 2.
- `neighbors: number` — Use the k nearest points including the centre, capped at the sample size. Choose a fixed tangent-to-normal axis ratio q ≥ 1 or estimate relative axis lengths by PCA. Rust calls neighbors neighborhood_size and uses axes_mode with axes_ratio for a fixed ratio.
- `axes: EllipsoidAxes` — The semi-axes: a ratio `>= 1` or `'pca'`. Required.

##### `wingComplex(points, opts)`

```typescript
wingComplex(points: PointCloud, opts: WingComplexOptions): Complex
```

The (q, θ)-wing complex at scale ε of a planar point cloud, a flag complex (not a nerve) ([39](https://topolab.ai/tda/docs/references/#weng-and-zhao-2026)). Pair births are analytic; the 1-skeleton is expanded to a flag complex by the Rust core. The (q, θ)-wing at scale ε has a shared half-segment of length qε and wing edges of length ε at angle θ. Values on the wing scale ε (`'epsilon'`).

Options (`WingComplexOptions`):

- `maxEpsilon?: number` — Drop the edges that enter above this ε, positive. Default `Infinity`.
- `maxSimplexDim?: number` — Largest simplex dimension, a non-negative integer. Default 3.
- `q: number` — Ratio of the shared half-segment to ε, in [0, 1]. Required.
- `theta: number` — The wing angle θ in radians, in (0, π/2]. Required.
- `normals: number | Float64Array<ArrayBufferLike> | number[]` — The unit normal at every point, `[x0, y0, x1, y1, …]`, or the number of nearest neighbours (an integer `>= 2`) from which to estimate them by an osculating-circle fit. Required.

##### `boxFiltration(points, opts)`

```typescript
boxFiltration(points: PointCloud, opts: BoxFiltrationOptions): BoxFiltration
```

Box filtration with the point cover, starting with one box per input point. For points in two or three dimensions this is a nerve ([2](https://topolab.ai/tda/docs/references/#alvarado-gupta-and-krishnamoorthy)): every point starts as a degenerate box and grows, a step at a time, inside the ℓ∞ ball of radius `j · stepSize` around itself (scale `'stepLength'`), following the paper's rule: expansion is worth taking when it covers other points (each worth `weight`) for less than it costs in added width (each unit worth `1 − weight`). Simplices enter when their boxes first intersect; boxes have the Helly property, so the flag complex of the intersection graph is the nerve and the nerve theorem applies.

Every value is a multiple of `stepSize`: compare diagrams only at equal `stepSize`. Deterministic, bit for bit: the steps are integer and the intersection tests exact. Duplicate, collinear and coincident points are accepted.

The build holds every box at every step, whether or not `boxes` returns them: `(numSteps + 1) · n · 2d` box coordinates of 2^28 or more are refused, with `boxes` `true` or `false`, by a `RangeError` whose message starts with `input too large:` (a larger `stepSize` or a smaller `maxSteps` takes fewer steps).

Options (`BoxFiltrationOptions`):

- `stepSize: number` — π > 0, finite: the step length and grid spacing. Required.
- `weight: number` — The weight α, in [0, 1]: 0 never grows (the discrete complex); 1 grows every box to its whole neighbourhood (the ℓ∞ Rips filtration on the grid). The paper's experiments use about 0.5. Required.
- `maxSteps?: number` — Stop after this many steps, a positive integer. Default: the paper's m, the first step whose neighbourhood covers the whole cloud.
- `maxSimplexDim?: number` — Largest simplex dimension, a non-negative integer. Default 3.
- `boxes?: boolean` — Also return every box at every step, `(numSteps + 1) · n` records. Default `false`. The build holds those boxes either way, so the step limit of `boxFiltration` applies with `false` too.

##### `cubicalComplex(image)`

```typescript
cubicalComplex(image: Grid): CubicalComplex
```

Every cell of the cubical complex of an image or a volume, T-construction (each value on a top-dimensional cell, every lower cell at the smallest value of the top cells containing it), by the Rust core: the cells, values and order of GUDHI's `Bitmap_cubical_complex`.

#### Shapes for drawing (`@topolab/tda`)

##### `ellipsoids(points, opts)`

```typescript
ellipsoids(points: PointCloud, opts: EllipsoidOptions): EllipsoidGeometry[]
```

The ellipsoids the two ellipsoid complexes fit at every point (the same fitting, so a drawing matches the complex), for renderers that draw them.

Options (`EllipsoidOptions`):

- `neighbors: number` — Use the k nearest points including the centre, capped at the sample size. Choose a fixed tangent-to-normal axis ratio q ≥ 1 or estimate relative axis lengths by PCA. Rust calls neighbors neighborhood_size and uses axes_mode with axes_ratio for a fixed ratio.
- `axes: EllipsoidAxes` — The semi-axes: a ratio `>= 1` or `'pca'`. Required.

##### `wings(points, opts)`

```typescript
wings(points: PointCloud, opts: WingOptions): WingGeometry[]
```

The wings `wingComplex` builds, for renderers that draw them.

Options (`WingOptions`):

- `q: number` — Ratio of the shared half-segment to ε, in [0, 1]. Required.
- `theta: number` — The wing angle θ in radians, in (0, π/2]. Required.
- `normals: number | Float64Array<ArrayBufferLike> | number[]` — The unit normal at every point, `[x0, y0, x1, y1, …]`, or the number of nearest neighbours (an integer `>= 2`) from which to estimate them by an osculating-circle fit. Required.

#### Persistence (`@topolab/tda`)

Each returns a diagram `{ pairs, scale, coeff }`, `pairs[k]` the pairs of Hₖ as `[birth, death, …]`, essential classes with `death = Infinity`. A builder's `…Persistence` function builds and reduces in one call and takes the builder's options plus `coeff` and `complex`.

##### `persistence(complex, opts?)`

```typescript
persistence(complex: ComplexLike, opts?: PersistenceOptions): Diagram
```

The persistence diagram of a filtered simplicial complex: one a builder returned, or one the caller builds as `{ vertices, offsets, filtrations }` (`scale` is read when present, `'value'` otherwise).

The complex must be closed (every face of every simplex listed, its vertices included) and monotone (no face valued above a coface); no simplex may be listed twice or list a vertex twice, and no value may be NaN (`Infinity`, `-Infinity` and `-0` are fine). Anything else is a `RangeError` naming the simplex. Vertex ids are any 32-bit integers; vertex order within a simplex and simplex order do not matter.

The Rust core puts the simplices in the documented order and its reducer computes the pairs over `Z/coeff`, in every dimension up to the complex's top one (an empty complex has an empty diagram). Within a dimension the finite pairs come in the order of their death simplex, then the essential classes in the order of their birth simplex: an order that depends on the complex only.

Options (`PersistenceOptions`):

- `coeff?: number` — The prime `p` of the coefficient field `Z/p`, from 2 to `2^31 − 1`. Default 2.
- `minPersistence?: number` — Leave out the finite pairs with `death − birth <= minPersistence` (GUDHI's `min_persistence`); essential pairs are always kept. A finite number `>= 0`. Default 0: only the pairs of length zero are left out. `1e-12` removes the bars one ulp long that rounding leaves on symmetric input such as a lattice.

##### `ripsPersistence(points, opts?)`

```typescript
ripsPersistence(points: PointCloud | DistanceMatrix, opts?: RipsPersistenceOptions): RipsPersistence
```

The Vietoris–Rips persistence diagram of a point cloud or of a distance matrix, H₀ up to dimension `maxDim`, by the Rust core without building the complex (persistent cohomology with clearing, implicit coboundaries and apparent pairs, after Ripser ([3](https://topolab.ai/tda/docs/references/#bauer-2021)); an edge collapse before H₂ and up). Distances are computed in double precision in GUDHI's order, so the diagram is GUDHI's, value for value, on dimensions 0 to `maxDim`; the classes a truncated complex reports in dimension `maxDim + 1` are not reported. A distance matrix is read in its strict lower triangle; `Infinity` entries are absent edges and no entry may be NaN or negative. A point cloud with two points whose squared distance overflows double precision is refused (a `RangeError`: rescale it). Within a dimension the pairs come in the engine's order. The Rips key holds the colex index of a simplex's vertices off its longest edge in 32 bits, so C(n, `maxDim`) must be below 2^32 for n points (at most 2,954 points at `maxDim` 3, 52 at 9); a larger input is refused with a `RangeError` whose message starts with `input too large:`.

With `representatives`, the pairs (the same multiset, every value bit; the order within a dimension may differ) come with a representative cycle or cocycle each (`RipsRepresentatives`). Representatives are computed on the uncollapsed filtration, which is slower on dense filtrations in dimension 2 and up; past a working column of 256 MiB, cocycles are refused (a `RangeError`, `input too large:`) and cycles are computed on the collapsed filtration instead (still cycles of the Rips complex, of the same bars).

Options (`RipsPersistenceOptions`):

- `maxDim?: number` — The highest homology dimension, an integer from 0 to 9. Default 1.
- `maxEdgeLength?: number` — Keep the simplices of diameter `<= maxEdgeLength`, non-negative. Default `Infinity`: the filtration is cut at the enclosing radius, past which every Rips complex is a cone, so no pair is lost.
- `coeff?: number` — The prime `p` of the coefficient field `Z/p`, from 2 to `2^31 − 1`. Default 2.
- `representatives?: boolean | RepresentativesOptions` — Also return a representative of every pair (`true` for the default `RepresentativesOptions`). Default `false`. The representatives of the pairs `minPersistence` leaves out are left out too.
- `minPersistence?: number` — Leave out the finite pairs with `death − birth <= minPersistence` (GUDHI's `min_persistence`); essential pairs are always kept. A finite number `>= 0`. Default 0: only the pairs of length zero are left out. `1e-12` removes the bars one ulp long that rounding leaves on symmetric input such as a lattice.

##### `cechPersistence(points, opts)`

```typescript
cechPersistence(points: PointCloud, opts: CechPersistenceOptions): BuilderPersistence<Complex>
```

The persistence of the Čech complex of a point cloud (`cechComplex`), built and reduced in one call. In dimensions 1 to 3 it uses the Delaunay–Čech complex. Its diagram agrees with the full Čech diagram in homology dimensions below `maxSimplexDim` ([4](https://topolab.ai/tda/docs/references/#bauer-and-edelsbrunner-2017)). Above dimension 3 it uses the full Čech complex (see `cechComplex`). Set `complex: true` to return the complex used in the computation. For Hₖ, set `maxSimplexDim` to at least k + 1. Missing simplices can leave cycles unfilled in the highest dimension retained.

Options (`CechPersistenceOptions`):

- `maxRadius: number` — Largest radius of a smallest enclosing ball, positive (`Infinity` allowed). Required.
- `maxSimplexDim?: number` — Largest simplex dimension, a non-negative integer. Default 3.
- `coeff?: number` — The prime `p` of the coefficient field `Z/p`, from 2 to `2^31 − 1`. Default 2.
- `complex?: boolean` — Also return the complex, as the builder returns it. Default `false`.
- `minPersistence?: number` — Leave out the finite pairs with `death − birth <= minPersistence` (GUDHI's `min_persistence`); essential pairs are always kept. A finite number `>= 0`. Default 0: only the pairs of length zero are left out. `1e-12` removes the bars one ulp long that rounding leaves on symmetric input such as a lattice.

##### `alphaPersistence(points, opts?)`

```typescript
alphaPersistence(points: PointCloud, opts?: AlphaPersistenceOptions): AlphaPersistence
```

Computes the persistent homology of the alpha complex up to dimension 3 in one call, with the same squared-radius range check as `alphaComplex`.

Options (`AlphaPersistenceOptions`):

- `weights?: Float64Array<ArrayBufferLike> | number[]` — The weight of each point, a squared radius (finite, non-negative): the regular triangulation's weight, not a coordinate. Default: all 0, the unweighted alpha complex.
- `maxSquaredRadius?: number` — Drop the simplices valued above this squared radius, positive (`Infinity` keeps all). Default `Infinity`.
- `relativeProjectionTolerance?: number` — Opt-in flattening, a finite number `>= 0`; default off. A cloud of full exact affine rank whose least-squares line (tried first) or plane moves no point farther than `relativeProjectionTolerance` times its extent (the largest distance from the centroid) is projected onto it, and the result is the exact (weighted) alpha complex of the projected points, weights unchanged, with `projectionInfo`. Exactly flat input is never changed.
- `coeff?: number` — The prime `p` of the coefficient field `Z/p`, from 2 to `2^31 − 1`. Default 2.
- `complex?: boolean` — Also return the complex, as the builder returns it. Default `false`.
- `minPersistence?: number` — Leave out the finite pairs with `death − birth <= minPersistence` (GUDHI's `min_persistence`); essential pairs are always kept. A finite number `>= 0`. Default 0: only the pairs of length zero are left out. `1e-12` removes the bars one ulp long that rounding leaves on symmetric input such as a lattice.

##### `orderKDelaunayMosaicPersistence(points, opts)`

```typescript
orderKDelaunayMosaicPersistence(points: PointCloud, opts: OrderKDelaunayMosaicPersistenceOptions): BuilderPersistence<OrderKDelaunayMosaic>
```

The persistence of `orderKDelaunayMosaic`, built and reduced in one call: homology up to `maxSimplexDim`.

Options (`OrderKDelaunayMosaicPersistenceOptions`):

- `k: number` — The cover multiplicity, a positive integer (at least `k + 3` points are needed). Required.
- `maxSquaredRadius?: number` — Drop the simplices valued above this squared radius, positive (`Infinity` keeps all). Default `Infinity`.
- `maxSimplexDim?: number` — Largest simplex dimension, a non-negative integer. Default 3 (the mosaic's own dimension).
- `coeff?: number` — The prime `p` of the coefficient field `Z/p`, from 2 to `2^31 − 1`. Default 2.
- `complex?: boolean` — Also return the complex, as the builder returns it. Default `false`.
- `minPersistence?: number` — Leave out the finite pairs with `death − birth <= minPersistence` (GUDHI's `min_persistence`); essential pairs are always kept. A finite number `>= 0`. Default 0: only the pairs of length zero are left out. `1e-12` removes the bars one ulp long that rounding leaves on symmetric input such as a lattice.

##### `ripsTypeEllipsoidPersistence(points, opts)`

```typescript
ripsTypeEllipsoidPersistence(points: PointCloud, opts: RipsTypeEllipsoidPersistenceOptions): BuilderPersistence<Complex>
```

The persistence of `ripsTypeEllipsoidComplex`, built and reduced in one call: homology up to `maxSimplexDim`.

Options (`RipsTypeEllipsoidPersistenceOptions`):

- `maxFiltration?: number` — Drop the simplices valued above this value of 2r (inclusive cutoff), positive (`Infinity` keeps all). Default `Infinity`.
- `maxSimplexDim?: number` — Largest simplex dimension, a non-negative integer. Default 2.
- `neighbors: number` — Use the k nearest points including the centre, capped at the sample size. Choose a fixed tangent-to-normal axis ratio q ≥ 1 or estimate relative axis lengths by PCA. Rust calls neighbors neighborhood_size and uses axes_mode with axes_ratio for a fixed ratio.
- `axes: EllipsoidAxes` — The semi-axes: a ratio `>= 1` or `'pca'`. Required.
- `coeff?: number` — The prime `p` of the coefficient field `Z/p`, from 2 to `2^31 − 1`. Default 2.
- `complex?: boolean` — Also return the complex, as the builder returns it. Default `false`.
- `minPersistence?: number` — Leave out the finite pairs with `death − birth <= minPersistence` (GUDHI's `min_persistence`); essential pairs are always kept. A finite number `>= 0`. Default 0: only the pairs of length zero are left out. `1e-12` removes the bars one ulp long that rounding leaves on symmetric input such as a lattice.

##### `ellipsoidalCechPersistence(points, opts)`

```typescript
ellipsoidalCechPersistence(points: PointCloud, opts: EllipsoidalCechPersistenceOptions): BuilderPersistence<Complex>
```

The persistence of `ellipsoidalCechComplex`, built and reduced in one call: homology up to `maxSimplexDim`.

Options (`EllipsoidalCechPersistenceOptions`):

- `maxRadius?: number` — Drop the simplices valued above this radius, positive (`Infinity` keeps all). Default `Infinity`; without one every triple reaches the solver, so pass one.
- `maxSimplexDim?: number` — Largest simplex dimension, a non-negative integer. Default 2.
- `neighbors: number` — Use the k nearest points including the centre, capped at the sample size. Choose a fixed tangent-to-normal axis ratio q ≥ 1 or estimate relative axis lengths by PCA. Rust calls neighbors neighborhood_size and uses axes_mode with axes_ratio for a fixed ratio.
- `axes: EllipsoidAxes` — The semi-axes: a ratio `>= 1` or `'pca'`. Required.
- `coeff?: number` — The prime `p` of the coefficient field `Z/p`, from 2 to `2^31 − 1`. Default 2.
- `complex?: boolean` — Also return the complex, as the builder returns it. Default `false`.
- `minPersistence?: number` — Leave out the finite pairs with `death − birth <= minPersistence` (GUDHI's `min_persistence`); essential pairs are always kept. A finite number `>= 0`. Default 0: only the pairs of length zero are left out. `1e-12` removes the bars one ulp long that rounding leaves on symmetric input such as a lattice.

##### `wingPersistence(points, opts)`

```typescript
wingPersistence(points: PointCloud, opts: WingPersistenceOptions): BuilderPersistence<Complex>
```

The persistence of `wingComplex`, built and reduced in one call: homology up to `maxSimplexDim`.

Options (`WingPersistenceOptions`):

- `maxEpsilon?: number` — Drop the edges that enter above this ε, positive. Default `Infinity`.
- `maxSimplexDim?: number` — Largest simplex dimension, a non-negative integer. Default 3.
- `q: number` — Ratio of the shared half-segment to ε, in [0, 1]. Required.
- `theta: number` — The wing angle θ in radians, in (0, π/2]. Required.
- `normals: number | Float64Array<ArrayBufferLike> | number[]` — The unit normal at every point, `[x0, y0, x1, y1, …]`, or the number of nearest neighbours (an integer `>= 2`) from which to estimate them by an osculating-circle fit. Required.
- `coeff?: number` — The prime `p` of the coefficient field `Z/p`, from 2 to `2^31 − 1`. Default 2.
- `complex?: boolean` — Also return the complex, as the builder returns it. Default `false`.
- `minPersistence?: number` — Leave out the finite pairs with `death − birth <= minPersistence` (GUDHI's `min_persistence`); essential pairs are always kept. A finite number `>= 0`. Default 0: only the pairs of length zero are left out. `1e-12` removes the bars one ulp long that rounding leaves on symmetric input such as a lattice.

##### `boxFiltrationPersistence(points, opts)`

```typescript
boxFiltrationPersistence(points: PointCloud, opts: BoxFiltrationPersistenceOptions): BuilderPersistence<BoxFiltration>
```

The persistence of `boxFiltration`, built and reduced in one call: homology up to `maxSimplexDim`. The step limit of `boxFiltration` applies, with `boxes` `true` or `false`.

Options (`BoxFiltrationPersistenceOptions`):

- `stepSize: number` — π > 0, finite: the step length and grid spacing. Required.
- `weight: number` — The weight α, in [0, 1]: 0 never grows (the discrete complex); 1 grows every box to its whole neighbourhood (the ℓ∞ Rips filtration on the grid). The paper's experiments use about 0.5. Required.
- `maxSteps?: number` — Stop after this many steps, a positive integer. Default: the paper's m, the first step whose neighbourhood covers the whole cloud.
- `maxSimplexDim?: number` — Largest simplex dimension, a non-negative integer. Default 3.
- `boxes?: boolean` — Also return every box at every step, `(numSteps + 1) · n` records. Default `false`. The build holds those boxes either way, so the step limit of `boxFiltration` applies with `false` too.
- `coeff?: number` — The prime `p` of the coefficient field `Z/p`, from 2 to `2^31 − 1`. Default 2.
- `complex?: boolean` — Also return the complex, as the builder returns it. Default `false`.
- `minPersistence?: number` — Leave out the finite pairs with `death − birth <= minPersistence` (GUDHI's `min_persistence`); essential pairs are always kept. A finite number `>= 0`. Default 0: only the pairs of length zero are left out. `1e-12` removes the bars one ulp long that rounding leaves on symmetric input such as a lattice.

##### `cubicalPersistence(image, opts?)`

```typescript
cubicalPersistence(image: Grid, opts?: CubicalPersistenceOptions): Diagram
```

The sublevel-set persistence diagram of an image or a volume, homology up to the number of axes. 2-D and 3-D grids run the Rust core (union-find with Alexander duality; H₁ of volumes by a cohomology reduction over `Z/coeff`); other grids (up to 16 axes) run the Rust core's reducer over its cells. The T diagram is GUDHI's bitmap complex's in every case, up to the sign of a zero on input holding both -0 and +0; within a dimension the pairs come in the engine's order. In 2-D the field does not change the diagram.

Options (`CubicalPersistenceOptions`):

- `construction?: "T" | "V"` — `'T'` (default): each value sits on a top-dimensional cell (pixel, voxel) and every lower cell enters at the smallest value among the top cells containing it. `'V'` (2-D only): each value sits on a vertex and every cell enters at the largest value among its vertices. The names follow CubicalRipser ([20](https://topolab.ai/tda/docs/references/#garin-et-al-2020)).
- `coeff?: number` — The prime `p` of the coefficient field `Z/p`, from 2 to `2^31 − 1`. Default 2.
- `minPersistence?: number` — Leave out the finite pairs with `death − birth <= minPersistence` (GUDHI's `min_persistence`); essential pairs are always kept. A finite number `>= 0`. Default 0: only the pairs of length zero are left out. `1e-12` removes the bars one ulp long that rounding leaves on symmetric input such as a lattice.

##### `zigzagPersistence(ops, opts?)`

```typescript
zigzagPersistence(ops: ZigzagOp[] | PackedZigzag, opts?: ZigzagPersistenceOptions): ZigzagPersistence
```

Zigzag persistence of a sequence of insertions and removals of cells, by the FastZigzag conversion ([13](https://topolab.ai/tda/docs/references/#dey-and-hou-2022)): the zigzag becomes one ordinary filtration of the cone over a non-repetitive copy of it, reduced over Z/2 and read back as zigzag intervals. Homology up to the highest cell dimension. Z/2 only; no representatives.

The operations must describe a zigzag of cell complexes, or the call is refused with a `RangeError` naming the operation: every face of an inserted cell is in the complex at that moment and has one dimension less; a vertex has no face, an edge two; the faces of a cell of dimension 2 or more form a cycle (every cell two dimensions down is a face of an even number of them); a cell is not inserted while it is in the complex, nor removed while it is not or while a coface of it is. When the operations have values, the values must be monotone (all non-decreasing or all non-increasing) and not NaN; either every operation has a value or none has.

Options (`ZigzagPersistenceOptions`):

- `minPersistence?: number` — Leave out the finite bars with `death − birth <= minPersistence`, measured in the units the bars are reported in (GUDHI's `min_persistence`); bars that persist after the last operation are always kept. When every operation has a value, the bars of `pairs` are measured on those values and `indexPairs` keeps every bar; otherwise the bars of `indexPairs` are measured in operations (a bar is at least one operation long, so `1` leaves out the bars that last one operation). A finite number `>= 0`. Default 0: nothing more is left out.

##### `insertOp(cell, boundary, dim, value?)`

```typescript
insertOp(cell: number, boundary: number[], dim: number, value?: number): InsertOp
```

Insert cell `cell` of dimension `dim` with faces `boundary`, at `value` if given.

##### `removeOp(cell, value?)`

```typescript
removeOp(cell: number, value?: number): RemoveOp
```

Remove cell `cell`, at `value` if given.

##### `vineyard(complex, frames, opts?)`

```typescript
vineyard(complex: ComplexLike, frames: ArrayLike<Vec>, opts?: VineyardOptions): Vineyard
```

The persistence vineyard of a filtered simplicial complex whose values change: `complex.filtrations` are the values at time 0, and `frames[m]` (one value per simplex, in the complex's order) those at time `m + 1`. Between two frames every value moves on a straight line, and the result follows every class of the persistence diagram through that homotopy over `Z/coeff`.

The algorithm is the linear-time transposition update ([9](https://topolab.ai/tda/docs/references/#cohen-steiner-edelsbrunner-and-morozov-2006)): the matrix decomposition behind `persistence` is computed once, at time 0, and repaired in time linear in the number of simplices each time two simplices adjacent in the filtration order exchange their places, instead of being recomputed.

The complex must be closed, and monotone at time 0 and at every frame (no face valued above a coface); every value must be finite. Anything else is a `RangeError` naming the simplex. Simplices of equal value keep their order, which at time 0 is the documented order of `Complex`: at a frame the vines' points with `death > birth` are the pairs of `persistence` of the complex with that frame's values (over the same `coeff`), and at any time in between those of the interpolated values.

Memory bounds a vineyard before its size limits do: the decomposition keeps U, every column addition of the reduction at time 0 (on tied or evenly spread values many times the number of simplices), and transpositions fill it in further. A vineyard that does not fit throws `TOO_LARGE` (phase `'boundary matrix'`). The same holds for `cubicalVineyard` and `ripsVineyard`.

Options (`VineyardOptions`):

- `coeff?: number` — The prime `p` of the coefficient field `Z/p`, from 2 to `2^31 − 1`. Default 2.
- `minPersistence?: number` — Leave out the vines whose `death − birth` is at most `minPersistence` at every breakpoint; essential vines are always kept. A finite number `>= 0`. Default 0: only the vines that never leave the diagonal are left out.
- `representatives?: VineyardRepresentativesOptions` — Also return one representative cycle per kept vine persisting at each requested time (`death > birth` at that time, or essential) in the requested dimensions. Every transposition at crossing time `<= t` is applied before the snapshot at `t` is taken.

##### `cubicalVineyard(images, opts?)`

```typescript
cubicalVineyard(images: ArrayLike<Grid>, opts?: VineyardOptions): CubicalVineyard
```

Compute the persistence vineyard of a sequence of images or volumes of the same shape, following the classes of the sublevel-set persistence diagram (T-construction, as in `cubicalPersistence`) across frames over `Z/coeff`.

Each image assigns values to the cells of one shared cubical complex, the T-construction complex of the grid: each top-dimensional cell (pixel or voxel) takes its own value, and each lower-dimensional cell takes the minimum value among the top-dimensional cells containing it. Between consecutive images, each cell's value moves linearly, and the vines follow that homotopy using the transposition updates of `vineyard`. At image `m`, the vine points with `death > birth` are the pairs of `cubicalPersistence(images[m], { coeff })`. Cell values are interpolated between images rather than pixel values: a lower-dimensional cell takes the linear interpolation of its two cell values, which can lie below the T-construction value of the interpolated image.

Every image must be a `Grid` with the same shape as `images[0]` and finite values.

Options (`VineyardOptions`):

- `coeff?: number` — The prime `p` of the coefficient field `Z/p`, from 2 to `2^31 − 1`. Default 2.
- `minPersistence?: number` — Leave out the vines whose `death − birth` is at most `minPersistence` at every breakpoint; essential vines are always kept. A finite number `>= 0`. Default 0: only the vines that never leave the diagonal are left out.
- `representatives?: VineyardRepresentativesOptions` — Also return one representative cycle per kept vine persisting at each requested time (`death > birth` at that time, or essential) in the requested dimensions. Every transposition at crossing time `<= t` is applied before the snapshot at `t` is taken.

##### `ripsVineyard(clouds, opts?)`

```typescript
ripsVineyard(clouds: ArrayLike<PointCloud>, opts?: RipsVineyardOptions): RipsVineyard
```

Compute the persistence vineyard of a moving point cloud, following the classes of the Vietoris–Rips persistence diagram across frames over `Z/coeff`. `clouds[m]` holds the same points in the same order at time `m`.

One shared complex serves all clouds: every simplex up to dimension `maxDim + 1` whose edges each have length at most `maxEdgeLength` in at least one cloud (all such simplices by default). Cloud `m` assigns each simplex the length of its longest edge there, as `ripsComplex` does, and between consecutive clouds each simplex's value moves linearly; the vines follow that homotopy using the transposition updates of `vineyard`. Simplex values are interpolated rather than point coordinates: between two clouds, a simplex takes the linear interpolation of its two lengths, not its length in the interpolated cloud.

At cloud `m`, the vine points with `death > birth` are the pairs of `ripsPersistence(clouds[m], { maxDim, coeff })`. With a finite `maxEdgeLength`, every vine is exact while `death` is below `maxEdgeLength`: at each cloud and at every time between consecutive clouds, the complex contains every simplex of value at most `maxEdgeLength` at its exact value. A death at or above `maxEdgeLength` indicates only that the class persists until at least `maxEdgeLength`.

Every cloud must have the same number of points and `d` as `clouds[0]`, with finite coordinates.

Options (`RipsVineyardOptions`):

- `maxDim?: number` — Maximum homology dimension, an integer from 0 to 9. Default 1.
- `maxEdgeLength?: number` — Keep an edge if its minimum length over all frames is at most the limit. Different edges may qualify in different frames. Evaluate retained simplices at their full frame values. Default `Infinity`: include every simplex up to dimension `maxDim + 1`, so every vine is exact.
- `coeff?: number` — The prime `p` of the coefficient field `Z/p`, from 2 to `2^31 − 1`. Default 2.
- `minPersistence?: number` — Minimum persistence threshold, a finite number `>= 0`. Omit vines whose `death − birth` is at most `minPersistence` at every breakpoint; essential vines are always kept. Default 0: omit only vines that never leave the diagonal.
- `representatives?: VineyardRepresentativesOptions` — Also return one representative cycle per kept vine persisting at each requested time (`death > birth` at that time, or essential) in the requested dimensions (up to `maxDim`). Every transposition at crossing time `<= t` is applied before the snapshot at `t` is taken.

##### `volumeOptimalCycles(complex, opts)`

```typescript
volumeOptimalCycles(complex: ComplexLike, opts: VolumeOptimalCyclesOptions): VolumeOptimalCycles
```

Experimental: volume-optimal cycles in dimension `dim`, by the merge-tree / Alexander-duality method ([35](https://topolab.ai/tda/docs/references/#obayashi-2018), §5). Meaningful for triangulations of convex domains in R^(dim + 1), such as alpha complexes. With `pair`, the cycle of that one finite pair (or the pair echoed with `found[0] === 0`); without, every finite pair's (longer than `minPersistence`), sorted by birth then death. The engine orders and checks the complex itself (closed, values non-decreasing from face to coface; a simplex's vertices in any order, none listed twice). The general L1 problem and stable volumes are not implemented.

Options (`VolumeOptimalCyclesOptions`):

- `dim: number` — The homology dimension `n − 1` of a triangulation of a convex domain in R^n, a non-negative integer. Required.
- `pair?: [number, number]` — One finite pair `[birth, death]`: find its cycle only. Default: every finite pair.
- `minPersistence?: number` — Without `pair`, leave out the pairs with `death − birth <= minPersistence` and their cycles (GUDHI's `min_persistence`); `pair` itself is always answered. A finite number `>= 0`. Default 0.

#### Reading diagrams (`@topolab/tda`)

Functions of one diagram, or of one homology dimension's pairs (`D.pairs[k]`), and the distances between two diagrams of one dimension: the code, signatures, checks and messages of `@topolab/ot`'s `diagramWasserstein` and `diagramBottleneck`.

##### `bettiNumbers(diagram, t)`

```typescript
bettiNumbers(diagram: Diagram, t: number): Uint32Array<ArrayBufferLike>
```

The Betti numbers at `t`, read off the diagram: entry `k` is the number of pairs of Hₖ with `birth <= t < death`, an essential class (death `Infinity`) counted at every `t >= birth`, `t = Infinity` included: the rank of Hₖ of the complex of the simplices valued `<= t`. One entry per dimension of the diagram. The Rust core counts these intervals in one pass per dimension.

##### `bettiCurve(diagram, grid)`

```typescript
bettiCurve(diagram: Diagram, grid: Vec): Uint32Array<ArrayBufferLike>[]
```

The Betti curves on `grid` (any order, no NaN): `curves[k][i]` is `bettiNumbers(diagram, grid[i])[k]`. One curve per dimension of the diagram. On an ordered grid the Rust core marks the first and last indices of each interval's range and sums the changes.

##### `persistenceLandscape(pairs, opts)`

```typescript
persistenceLandscape(pairs: Vec, opts: PersistenceLandscapeOptions): Float64Array<ArrayBufferLike>[]
```

The persistence landscape of one dimension's pairs `[birth, death, …]`: `λ_k(t)` is the k-th largest of `max(0, min(t − birth, death − t))` over the finite pairs, counted with multiplicity (0 when fewer than k pairs hold `t` strictly inside). Essential pairs carry no tent. Returns `layers` arrays, `landscape[k − 1][i] = λ_k(grid[i])`. Each value is one tent evaluated as `min(t − birth, death − t)` (by the Rust core), so the result does not depend on how the work is ordered.

Options (`PersistenceLandscapeOptions`):

- `grid: Vec` — The points at which to evaluate, finite, any order. Required.
- `layers?: number` — How many landscape functions, λ₁ … λ_layers, a positive integer (`layers · grid.length` at most 2^27). Default 1.

##### `persistenceImage(pairs, opts)`

```typescript
persistenceImage(pairs: Vec, opts: PersistenceImageOptions): PersistenceImage
```

The persistence image of one dimension's pairs ([1](https://topolab.ai/tda/docs/references/#adams-et-al-2017)): each finite pair with `death > birth` adds `persistence^weightPower` times the normalized Gaussian integral over the pixel. The two normal CDF differences use the pixel edges, centre (birth, persistence) and standard deviation sigma. The diagonal has zero weight. The result is a `Grid`-shaped image (it can be fed to `cubicalPersistence`).

Options (`PersistenceImageOptions`):

- `resolution: number | [number, number]` — Pixels: `n` for `n × n`, or `[rows, columns]`, NumPy's order (rows along persistence, columns along birth); at most 2^27 pixels. Required.
- `bounds?: "auto" | ImageBounds` — The region covered, or `'auto'` (default): the finite pairs' births and persistences padded by 10 %, persistence from 0.
- `sigma?: number` — The standard deviation of the Gaussian at each pair, positive and finite. Default 0.1.
- `weightPower?: number` — A pair weighs `persistence^weightPower`, finite. Default 1.

##### `diagramWasserstein(D, E, opts)`

```typescript
diagramWasserstein(D: Vec, E: Vec, opts: DiagramWassersteinOptions): DiagramMatching
```

The exact Wasserstein distance of order `order` between two persistence diagrams of one homology dimension, each a flat `[birth, death, …]` array. Essential points (`death = Infinity`, `birth = -Infinity`, or both) are matched among their own kind by their finite coordinate; differing counts of a kind give `Infinity` (as GUDHI and Hera).

Distances between points and to the diagonal are computed without overflow or underflow wherever they are representable. The distance is returned only when the powers it is summed from are: a distance to the power `order` that overflows, or a sum of powers below 2⁻⁹⁴⁰ while the diagrams differ, throws a `RangeError` that says so. As `W_q(kD, kE) = k · W_q(D, E)`, scaling the diagrams (down for an overflow, up for an underflow) or a lower `order` brings the powers into range. Dense finite-point costs are limited to 16,777,216 entries (128 MiB, about 4,096 finite points per side); a larger request throws, before allocation, a `RangeError` whose message starts with `input too large:` and gives the count and the limit (use fewer points, or `diagramBottleneck`, which builds no matrix).

Options (`DiagramWassersteinOptions`):

- `order: number` — The Wasserstein order q, finite and ≥ 1. Required: GUDHI defaults to 1, Dionysus and giotto-tda to 2.
- `internalP?: number` — The ground metric `L_p` between points, ≥ 1 or `Infinity`. Default `Infinity` (GUDHI's).

##### `diagramBottleneck(D, E)`

```typescript
diagramBottleneck(D: Vec, E: Vec): DiagramMatching
```

The exact bottleneck distance (L∞ ground metric) between two persistence diagrams of one homology dimension, with an optimal matching. Essential points are matched as by `diagramWasserstein`, and differing counts give `Infinity`. Distances between finite points and to the diagonal never overflow; a finite distance that a double cannot hold (matched essential points about `1e308` apart) throws a `RangeError`, as `diagramWasserstein` does.

#### Two-parameter persistence (`@topolab/tda`)

Persistent homology over two parameters at once, over Z/2. A module is carried by its minimal presentation `{ xs, ys, generators, relations, offsets, rows, degree }`, a plain object of typed arrays: `functionRipsPresentation`, `degreeRipsPresentation` and `bifiltrationPresentation` compute one, as does `firepPresentation` from a chain complex; `bigradedBetti` and `barcode` read it, and `coarsenPresentation` coarsens it onto a grid as RIVET does. `parseRivetInput` reads a RIVET input file and `rivetPresentation` computes its module. For minimal presentations see [33](https://topolab.ai/tda/docs/references/#lesnick-and-wright-2022), for the fibered barcode see [32](https://topolab.ai/tda/docs/references/#lesnick-and-wright-2015) and for lazy bigraded reduction see [29](https://topolab.ai/tda/docs/references/#kerber-and-rolle-2021). The augmented arrangement, for many barcodes along lines, is `augmentedArrangement` in `@topolab/tda/experimental`.

##### `functionRipsPresentation(points, values, opts?)`

```typescript
functionRipsPresentation(points: PointCloud | DistanceMatrix, values: ArrayLike<number>, opts?: FunctionRipsPresentationOptions): Presentation
```

The minimal presentation of the degree-`degree` homology of the function-Rips bifiltration of a point cloud or a distance matrix: the simplex on a set of points is present at `(a, r)` when every point has function value `<= a` and every pair is at distance `<= r`. `values[i]` is the function at point `i` (for instance a codensity, so that dense regions come first). Degrees 0, 1 and 2 never build the complex (degrees 0 and 1 take thousands of points, degree 2 hundreds); higher degrees build it up to dimension `degree + 1`.

Options (`FunctionRipsPresentationOptions`):

- `degree?: number` — Homology degree, a non-negative integer. Default 1.
- `maxEdgeLength?: number` — Largest edge kept, non-negative. Default `Infinity` (every pair).

##### `degreeRipsPresentation(points, opts?)`

```typescript
degreeRipsPresentation(points: PointCloud | DistanceMatrix, opts?: DegreeRipsPresentationOptions): Presentation
```

The minimal presentation of the degree-`degree` homology of the degree-Rips bifiltration of a point cloud or a distance matrix: at `(−k, r)`, the Rips complex at scale `r` on the points with at least `k` other points within `r`. The first coordinate is minus the degree, so that the complex grows along both axes; it needs no function on the points. Every simplex has one grade per degree its points reach, so the cost grows with the number of simplices times the number of points: for small clouds (about 60 points in degree 1 take a second).

Options (`DegreeRipsPresentationOptions`):

- `degree?: number` — Homology degree, a non-negative integer. Default 1.
- `maxEdgeLength?: number` — Largest edge kept, non-negative; degrees are counted among the edges kept. Default `Infinity`.

##### `bifiltrationPresentation(bifiltration, opts?)`

```typescript
bifiltrationPresentation(bifiltration: Bifiltration, opts?: BifiltrationPresentationOptions): Presentation
```

The minimal presentation of the degree-`degree` homology of any bifiltered cell complex, one grade a cell or several, over Z/2.

Options (`BifiltrationPresentationOptions`):

- `degree?: number` — Homology degree, a non-negative integer. Default 1.

##### `bigradedBetti(presentation)`

```typescript
bigradedBetti(presentation: Presentation): BigradedBetti
```

The bigraded Betti numbers ξ₀, ξ₁, ξ₂ of a presented module (the grades of the generators, the relations and the relations among relations, with multiplicity) and its Hilbert function, the dimension of the module at every point of the plane.

##### `barcode(presentation, line)`

```typescript
barcode(presentation: Presentation, line: SliceLine): Barcode
barcode(presentation: Presentation, lines: readonly SliceLine[]): Barcode[]
```

The fibered barcode of a presented module: its barcode along each given line of non-negative slope. Restricted to such a line, a two-parameter module is a one-parameter module, and this is its barcode, in the line's parameter. One line gives one barcode; an array of lines an array of barcodes, in one call. The Rust core builds each line, as the crate's `Line::new` (a direction, normalised) or `Line::from_angle` (an angle: 0, 45 and 90 degrees exactly, others from the cosine and sine of the `libm` crate, a port of musl's) builds it, and returns it as the barcode's `point` and `direction`: the same bits in every JavaScript engine, in the Python package and from the crate.

##### `coarsenPresentation(presentation, opts?)`

```typescript
coarsenPresentation(presentation: Presentation, opts?: CoarsenPresentationOptions): Presentation
```

The minimal presentation of the module coarsened onto a grid, as RIVET coarsens with `--xbins` and `--ybins`: `xbins` values evenly spaced over `xRange`, the last at its end (`lo + k (hi − lo) / xbins`, `k = 1 … xbins`), the same for `y`, and every grade rounded up to the grid. The coarsened module at a point is the module at the largest grid point below it, so fewer grades, fewer anchors and a smaller augmented arrangement, at the price of moving every interval's ends up to the grid.

Options (`CoarsenPresentationOptions`):

- `xbins?: number` — Bins on the first axis (RIVET's `--xbins`), a non-negative integer. Default 0: the axis as it is. So is an axis with at most this many distinct grades.
- `ybins?: number` — Bins on the second axis (RIVET's `--ybins`), as `xbins`.
- `xRange?: ArrayLike<number>` — `[lo, hi]` covered by the bins of the first axis. Default: from the smallest to the largest first coordinate of the grades. `hi` must be at least the largest one.
- `yRange?: ArrayLike<number>` — `[lo, hi]` covered by the bins of the second axis, as `xRange`.

##### `firepPresentation(firep, opts?)`

```typescript
firepPresentation(firep: Firep, opts?: FirepPresentationOptions): Presentation
```

The minimal presentation of the homology of a chain complex of free bigraded modules at its middle (RIVET's FIRep input), over Z/2.

Options (`FirepPresentationOptions`):

- `degree?: number` — The homology degree recorded in the result (the module is the homology at `C1` whatever it is). Default 1.

##### `parseRivetInput(text)`

```typescript
parseRivetInput(text: string): RivetInput
```

Reads the text of a RIVET input data file into plain data, as `RivetInput`. The six kinds of file of RIVET 1.1 are read: `points`, `points_fn`, `metric`, `metric_fn`, `bifiltration` (multicritical allowed) and `firep`; `--datatype` selects the kind and `points` when the flag is absent. A distance matrix is read in either of the two forms the documentation gives, and the upper-triangular one is expanded to the full symmetric matrix. A bifiltration keeps the file's simplex order, and every facet must itself be listed as a simplex, on any line of the file (a file with no simplex is the empty bifiltration, as in RIVET); with `--xreverse` (`--yreverse`) the x (y) coordinate of every grade is negated, so that the result is an increasing bifiltration. The grades of a firep are as the file gives them; a firep's reverse flags are kept in `flags` only. `--maxdist` must be a decimal number, `--homology` an integer from 0 to 254, `--xbins` and `--ybins` non-negative integers. The Rust crate reads the file (`parse_rivet_input`), so it needs the module.

##### `rivetPresentation(text, opts?)`

```typescript
rivetPresentation(text: string, opts?: RivetPresentationOptions): Presentation
```

The minimal presentation of the module the RIVET input file `text` describes, in degree `degree` or the file's `--homology`, built as RIVET 1.1 builds it (by the Rust crate's `rivet_presentation`):

- A point cloud or a metric space with function values (`points_fn`,
  `metric_fn`) gives the function-Rips bifiltration
  (`functionRipsPresentation`); `--xreverse` filters by decreasing value
  (the values negated), and `--bifil degree` gives the degree-Rips
  bifiltration instead.
- Without function values (`points`, `metric`) it is the degree-Rips
  bifiltration (`degreeRipsPresentation`, whose first coordinate is minus
  the degree); `--bifil function` gives the function-Rips bifiltration of
  `balldensity[]`, by decreasing value.
- `--function balldensity[r]`, `gaussian[σ]` or `eccentricity[p]`
  computes the function on the points or the metric space (values in the
  file are not used) and gives its function-Rips bifiltration, whatever
  `--bifil` says: the ball density `C·#{y : d(x, y) <= r}`, the Gaussian
  density `C·Σ_y exp(−d(x, y)²/(2σ²))` (`C` makes the values sum to 1) and
  the eccentricity `(Σ_y d(x, y)^p / n)^(1/p)`. Empty brackets take
  RIVET's defaults: `r` and `σ` RIVET 1.1's 20th percentile of the
  distances (entry `⌊M/5⌋ − 1` of the distances of all `M` pairs in
  increasing order, coincident points' zeros counted; 0 when `M < 5`, and
  then a point's density counts the points that coincide with it), and
  `p = 1`. `p` may be any real number at least 1, as RIVET's documentation
  defines it (RIVET 1.1 truncates it to an integer). The filtration is by
  decreasing value, with or without `--xreverse`, as RIVET's documentation
  sets it.
- A bifiltration gives `bifiltrationPresentation` (no simplices, the zero
  module), a FIRep `firepPresentation`.

Rips bifiltrations go up to `--maxdist`. Without `degree` the degree is the file's `--homology`, and 0 without it, as in RIVET (the other presentation functions default to 1); `degree` overrides the file, as `-H` on RIVET's command line does. The result's `degree` is the degree used.

`--xbins` and `--ybins` coarsen the module as RIVET does: on an axis with `b` bins whose bifiltration has more than `b` distinct grades (every cell's), the grid is the `b` values `lo + k (hi − lo) / b`, `k = 1 … b`, from the least grade `lo` to the greatest `hi` of the bifiltration on that axis, and every grade is rounded up to it (`coarsenPresentation`'s rounding). An axis with 0 bins or at most `b` distinct grades is left as it is. The grades of a Rips bifiltration are the function values, or minus the degrees from the largest degree to 0, and 0 and the length of every edge up to `--maxdist`; those of a bifiltration every grade of every cell, of a FIRep the grades of its generators.

The file is refused as `parseRivetInput` refuses it; `--function user` on a file without function values, a `--function` of another form, `--yreverse` on a Rips bifiltration, a negative `--maxdist` on one and a negative distance are refused with a `RangeError`, as is what the builder refuses. To read the file's data, use `parseRivetInput`.

Options (`RivetPresentationOptions`):

- `degree?: number` — Homology degree, an integer from 0 to 254 (RIVET's `-H`). Default: the file's `--homology`, else 0, as in RIVET.

### `@topolab/tda/ladder`

| Export | Kind | What it is |
|---|---|---|
| `cl4Catalogue` | function | The 76 indecomposables (decomposition order) and the 76 courses. |
| `CL4Course` | interface | One of the 76 alternating zigzag courses of the CL(4) course list. |
| `CL4Decomposition` | interface | The decomposition of the homology in degree `q` of a ladder filtration on CL(n), `n ≤ 4`. |
| `CL4Indecomposable` | interface | One of the 76 indecomposables of CL(4). |
| `clnCatalogue` | function | The indecomposables of CL(n), `n ≤ 4`, in the order of their extensions by zero in `cl4Catalogue` — 3, 11, 29 and 76 of them for n = 1…4. |
| `CLnIndecomposable` | interface | An indecomposable representation of the equioriented commutative ladder CL(n). |
| `connectedPersistenceDiagram` | function | The connected persistence diagram (Definition 4.7) as a `topolab.cpd.v2` record. |
| `courseRank` | function | The course function (4.1) of the degree-`q` homology: the multiplicity of the longest interval in the tour along an alternating zigzag course, labels as `[column, row]` (`F(1) → F(2) ← F(3) → …`). |
| `CpdLineSegmentV2` | interface | A line segment of `topolab.cpd.v2`, endpoints by coordinate. |
| `CpdPointV2` | interface | A point of `topolab.cpd.v2`: `(birth, death)` with death EXCLUSIVE. |
| `CpdRecordMeta` | interface | What a record says about its data; everything else is filled in. |
| `CpdRecordV2` | interface | The versioned record uses an exclusive right endpoint, one greater than the last included column. |
| `decomposeCL4` | function | The exact indecomposable decomposition of the degree-`q` homology over GF(p) of a ladder filtration on CL(n), `n ≤ 4`: 76 zigzag persistence computations (one per course), then `d = A⁻¹ r` solved exactly. |
| `FlatLadderFiltration` | interface | A ladder filtration in the flat form the engine takes and returns. |
| `flattenLadderFiltration` | function | The flat form of a filtration (no copy when it already is flat). |
| `intervalApproximation` | function | The source-sink interval approximation of the homology in degree `q` of a ladder filtration, from `n(n+1)/2` zigzag persistence computations. |
| `IntervalApproximation` | interface | The source-sink interval approximation of the homology in degree `q` (arrays in interval order). |
| `intervalName` | function | `[b,d]_1`, `[b,d]_2` or `[b2,d2]_2 ⊔ [b1,d1]_1`; a value that is not a `LadderInterval` is a `TypeError` or `RangeError`. |
| `isLoaded` | function | Whether the engine is loaded (a `load` has resolved and no `unload` followed). |
| `LadderFiltration` | interface | A ladder filtration on CL(n). |
| `LadderInterval` | interface | An interval of CL(n), (4.2): a run `[birth, last]` in the upper row, the lower row, or both with `upper.birth ≤ lower.birth ≤ upper.last ≤ lower.last`. |
| `LadderOptions` | interface | Homology dimension and coefficient field. |
| `load` | function | Load the engine. |
| `LoadSource` | type | Where `load` reads a module from: a URL (or its string; in Node the string must be an absolute URL, such as a `file:` URL) or request, a fetch `Response` (or a promise of one), the bytes (an `ArrayBuffer`, or any view of one: a typed array, a Node `Buffer` or a `DataView`), or a compiled `WebAssembly.Module`. |
| `PointCloud` | interface | A point cloud: `n` points of `d` coordinates, row-major (`coords[i·d + c]`). |
| `ripsThinningModel` | function | The thinning model ([26](https://topolab.ai/tda/docs/references/#hiraoka-nakashima-obayashi-and-xu-2023), §5.2) with Vietoris–Rips complexes: the upper row is the Rips filtration of the cloud, the lower row the Rips filtration of the points kept, both at the given edge lengths. |
| `RipsThinningModelOptions` | interface | Options of `ripsThinningModel`. |
| `unload` | function | Drop the engine, so that its memory can be reclaimed. |
| `version` | function | The version of the loaded engine (equal to the package's). |

#### Loading (`@topolab/tda/ladder`)

A WebAssembly module of its own (`@topolab/tda/ladder.wasm`), loaded apart from the root's.

##### `load(source?)`

```typescript
load(source?: LoadSource): Promise<void>
```

Load the engine. Without `source` it is read from `ladder.wasm` next to the package's code (`@topolab/tda/ladder.wasm`): from the file in Node, by `fetch` in a browser, where bundlers that understand `new URL(…, import.meta.url)` resolve it. Nothing is written to `globalThis`.

Concurrent calls behave as the root module's `load` does. Once the engine is loaded, `load` returns the same resolved promise and ignores `source`. While a load is in progress, a call with the same `source` (the same value, or none both times) shares that load and its outcome. A call with another `source` waits for the load in progress: if it succeeds, the call resolves too, without using its own `source`; if it fails, the call does not share that failure but loads from its own `source`. A failed load is not kept, so a later call can retry with a corrected source; `unload` rejects every load in progress.

##### `unload()`

```typescript
unload(): void
```

Drop the engine, so that its memory can be reclaimed. Results already returned are copies and stay valid; functions that need the engine throw until `load` is called again; a load in progress rejects.

##### `isLoaded()`

```typescript
isLoaded(): boolean
```

Whether the engine is loaded (a `load` has resolved and no `unload` followed).

##### `version()`

```typescript
version(): string
```

The version of the loaded engine (equal to the package's).

#### Ladder filtrations (`@topolab/tda/ladder`)

##### `ripsThinningModel(cloud, opts)`

```typescript
ripsThinningModel(cloud: PointCloud, opts: RipsThinningModelOptions): FlatLadderFiltration
```

The thinning model ([26](https://topolab.ai/tda/docs/references/#hiraoka-nakashima-obayashi-and-xu-2023), §5.2) with Vietoris–Rips complexes: the upper row is the Rips filtration of the cloud, the lower row the Rips filtration of the points kept, both at the given edge lengths. Rips of a subset is the full subcomplex of Rips of the whole cloud, so the rows nest.

Options (`RipsThinningModelOptions`):

- `keep: ArrayLike<number | boolean>` — Whether each point survives the thinning (is in the lower row's cloud), one entry per point: `true` or `1` to keep it, `false` or `0`. Required.
- `edgeLengths: ArrayLike<number>` — The edge lengths `ℓ_1 < … < ℓ_n`, finite, non-negative and strictly increasing: a simplex enters at the first `ℓ_i` at least its diameter (its longest edge). Required.
- `maxSimplexDim?: number` — The largest simplex dimension built (degree `q` needs `q + 1`), an integer from 0 to 8. Default 2.

##### `flattenLadderFiltration(f)`

```typescript
flattenLadderFiltration(f: LadderFiltration): FlatLadderFiltration
```

The flat form of a filtration (no copy when it already is flat).

##### `intervalApproximation(f, opts)`

```typescript
intervalApproximation(f: LadderFiltration, opts: LadderOptions): IntervalApproximation
```

The source-sink interval approximation of the homology in degree `q` of a ladder filtration, from `n(n+1)/2` zigzag persistence computations.

Options (`LadderOptions`):

- `dim: number` — The homology dimension q, an integer from 0 to 61 (a simplex has at most 64 vertices). Required.
- `coeff?: number` — The prime p of the coefficient field GF(p), from 2 to `2^31 − 1`. Default 2.

##### `connectedPersistenceDiagram(a, meta)`

```typescript
connectedPersistenceDiagram(a: IntervalApproximation, meta: CpdRecordMeta): CpdRecordV2
```

The connected persistence diagram (Definition 4.7) as a `topolab.cpd.v2` record. Points carry EXCLUSIVE deaths: the interval `[b, d]` of a row is the point `(b, d + 1)`, and a two-row interval `[b2,d2]_2 ⊔ [b1,d1]_1` is the line segment from `(b2, d2 + 1)` to `(b1, d1 + 1)`. Zero multiplicities are omitted. Line segment multiplicities can be negative. `a` is what `intervalApproximation` returns (a ladder of length at least 2: CL(1) has no diagram); `meta` is checked as `CpdRecordMeta` describes, an unknown key included.

##### `intervalName(iv)`

```typescript
intervalName(iv: LadderInterval): string
```

`[b,d]_1`, `[b,d]_2` or `[b2,d2]_2 ⊔ [b1,d1]_1`; a value that is not a `LadderInterval` is a `TypeError` or `RangeError`.

##### `decomposeCL4(f, opts)`

```typescript
decomposeCL4(f: LadderFiltration, opts: LadderOptions): CL4Decomposition
```

The exact indecomposable decomposition of the degree-`q` homology over GF(p) of a ladder filtration on CL(n), `n ≤ 4`: 76 zigzag persistence computations (one per course), then `d = A⁻¹ r` solved exactly. For `n < 4` the filtration is extended by zero into CL(4) — every entry column shifted by `4 − n`, so the first `4 − n` columns are empty — and the summands are mapped back to CL(n) by dropping those columns. The embedding is exact: extension by zero is fully faithful, so it preserves indecomposability and multiplicities, and the engine checks that no summand meets the padded columns. The engine refuses (throws) rather than return a non-integral or negative multiplicity.

Options (`LadderOptions`):

- `dim: number` — The homology dimension q, an integer from 0 to 61 (a simplex has at most 64 vertices). Required.
- `coeff?: number` — The prime p of the coefficient field GF(p), from 2 to `2^31 − 1`. Default 2.

##### `courseRank(f, labels, opts)`

```typescript
courseRank(f: LadderFiltration, labels: readonly (readonly [number, number])[], opts: LadderOptions): number
```

The course function (4.1) of the degree-`q` homology: the multiplicity of the longest interval in the tour along an alternating zigzag course, labels as `[column, row]` (`F(1) → F(2) ← F(3) → …`). One zigzag computation.

Options (`LadderOptions`):

- `dim: number` — The homology dimension q, an integer from 0 to 61 (a simplex has at most 64 vertices). Required.
- `coeff?: number` — The prime p of the coefficient field GF(p), from 2 to `2^31 − 1`. Default 2.

##### `cl4Catalogue()`

```typescript
cl4Catalogue(): { readonly indecomposables: readonly CL4Indecomposable[]; readonly courses: readonly CL4Course[]; }
```

The 76 indecomposables (decomposition order) and the 76 courses.

##### `clnCatalogue(n)`

```typescript
clnCatalogue(n: number): readonly CLnIndecomposable[]
```

The indecomposables of CL(n), `n ≤ 4`, in the order of their extensions by zero in `cl4Catalogue` — 3, 11, 29 and 76 of them for n = 1…4.

### `@topolab/tda/experimental`

| Export | Kind | What it is |
|---|---|---|
| `augmentedArrangement` | function | **Experimental.** The augmented arrangement of a presented module ([32](https://topolab.ai/tda/docs/references/#lesnick-and-wright-2015)): the lines of non-negative slope cut into cells, each with a barcode template, so that the barcode along any line costs locating its cell and one push per grade. |
| `AugmentedArrangement` | interface | The augmented arrangement of a presented module, built once by `augmentedArrangement` and held in the module's memory. |
| `prepareComplex` | function | **Experimental.** Validate, copy and prepare `complex` once, for repeated persistence queries (other fields, other `minPersistence` cutoffs). |
| `PreparedComplex` | interface | A validated, reusable copy of a filtered complex for repeated persistence queries. |

#### Prepared complexes (`@topolab/tda/experimental`)

Experimental: may change or go away in any release. Uses the module the root's `load()` loaded; the handle owns native memory until `dispose()` or `unload()`.

##### `prepareComplex(complex)`

```typescript
prepareComplex(complex: ComplexLike): PreparedComplex
```

**Experimental.** Validate, copy and prepare `complex` once, for repeated
persistence queries (other fields, other `minPersistence` cutoffs). The
checks are those of `persistence`: a complex that `persistence` refuses,
`prepareComplex` refuses with the same error, and no handle is created.

Ownership:
- The snapshot is a copy: changing the input arrays afterwards does not
  change it. A changed topology or filtration needs a new handle.
- Every diagram is an independent copy and remains valid after disposal
  or `unload()`; diagrams can be sent through `postMessage`.
- The handle belongs to the module instance (one per thread) that made it
  and cannot be transferred or cloned. Another worker prepares its own
  snapshot from the plain complex.
- `dispose()` is idempotent; `persistence` on a disposed handle throws an
  `Error`.
- `unload()` disposes every outstanding handle, and a later `load()` never
  revives one. So does a trap of the module (a call that runs out of
  memory), which replaces its instance. Undisposed handles stay allocated until `unload()`, so dispose
  each one explicitly.
- Native allocations are freed on disposal, but the wasm linear memory
  does not shrink: its high-water mark stays until the module is unloaded
  and collected.

The ordinary `persistence(complex)` stays stateless; nothing here caches a caller's object or a result.

##### `augmentedArrangement(presentation)`

```typescript
augmentedArrangement(presentation: Presentation): AugmentedArrangement
```

**Experimental.** The augmented arrangement of a presented module
([32](https://topolab.ai/tda/docs/references/#lesnick-and-wright-2015)):
the lines of non-negative slope cut into cells, each with a barcode
template, so that the barcode along any line costs locating its cell
and one push per grade. Building it costs about one vineyard update per
pair of cells and grades exchanged; the number of cells grows with the
square of the number of anchors, so a large module is first coarsened
(`coarsenPresentation`).

Ownership is that of `prepareComplex`: the arrangement is a copy, held until `dispose()` or `unload()`, tied to the module instance (one per thread) that built it; every barcode is an independent copy.

<!-- END GENERATED API REFERENCE -->

## Development

### Building from source

**Prerequisites** (the versions the CI workflow pins):
- Rust 1.98.1 with the `wasm32-unknown-unknown` target (`rustup target add wasm32-unknown-unknown`): the module (`rust/tda-wasm`) and the commutative-ladder module (`rust/tda-ladder-wasm`) are Rust, each its own wasm module
- `wasm-bindgen-cli` 0.2.129 (`cargo install wasm-bindgen-cli --locked --version 0.2.129`), and binaryen 132's `wasm-opt` and `wasm-dis` (the module's build checks both versions; the ladder module ships unoptimised without `wasm-opt`)
- Node.js 22 or later (the local test gate runs Node 22 and 24)

No C or C++ compiler is needed.
GUDHI's Python package is used by some tests and fixture generators only.

```bash
git clone <the repository URL>
cd tda-wasm
npm ci
npm run build    # the TypeScript API, the WebAssembly module, the ladder engine
npm test
```

This compiles the Rust code to WebAssembly (`dist/tda.wasm` and its
wasm-bindgen glue `dist/pkg/tda_wasm.js`; see
[WASM module size](#wasm-module-size)), the ladder engine to `dist/ladder/`,
and the TypeScript API into `dist/`.

To use a local build in another project, pack the checkout and install the
tarball:

```bash
npm pack                                         # in the checkout: topolab-tda-<version>.tgz
npm install /path/to/topolab-tda-<version>.tgz   # in your project
```

### Scripts

```bash
npm run build          # everything: the TypeScript API, the WebAssembly module, the ladder engine
npm run build:ts       # the TypeScript API only (dist/*.js, dist/*.d.ts)
npm run build:wasm     # the WebAssembly module only (dist/tda.wasm, dist/pkg/)
npm run build:ladder   # the ladder engine only (dist/ladder/)
npm run dev            # tsc --watch
npm run typecheck      # tsc --noEmit
npm test                                                        # scripts/sync-ot-diagram.mjs --check, then every test/*.test.mjs
npm run test:rust                                               # Rust core: rustfmt check, clippy -D warnings, native tests
npm run test:ladder:rust                                        # ladder engine: rustfmt, clippy, cargo test, the CL(4) data check
npm run docs                                                    # the TypeDoc API reference into docs/api/ (not committed)
npm run docs:api                                                # regenerate this manual's API Reference
npm run docs:api:check # fail when the API Reference is stale
npm run prepare:release                                         # build and pack dist/ and the notices into tda-wasm-dist.tar.gz
```

`scripts/sync-ot-diagram.mjs --check` verifies that the files of
`rust/tda-core/src/distances` are the ot-core files
`rust/tda-core/src/distances/UPSTREAM.json` records, by SHA-256; `--compare` compares them with a checkout of @topolab/ot and
`--from` copies a newer ot-core.

### Build configuration

`npm run build:wasm` (`scripts/build_wasm.sh`) has one mode: Cargo's release
profile (`rust/Cargo.toml`: `opt-level = 3`, fat LTO, one codegen unit,
`panic = "abort"`) with WASM SIMD, then `wasm-opt -O3`, then
`scripts/f64_lane_reads.mjs`, which rewrites each `f64x2.extract_lane k`
into `i64x2.extract_lane k; f64.reinterpret_i64` (the same bits; V8 then
reads the lane through a general-purpose register, which Rosetta for Linux
executes correctly; see [Requirements](#requirements)). A Rust panic is a
trap; `call()` in `src/load.ts` then drops the instance and throws an
`Error`, and the next `load()` instantiates the module afresh. The engines
are written not to panic on any input (the raw edge corpora,
`test/raw_*.test.mjs`, check that none traps).

## Demos

### Python demo (native GUDHI)

**File:** `demos/python_alpha_demo.py`

```bash
pip install -r demos/requirements.txt
python3 demos/python_alpha_demo.py
```

### WebAssembly validation demo

The browser demo checks simplex counts against the weighted 3D reference fixture.
After building the package, run `npm run demo:wasm` and open
`http://localhost:8000/demos/wasm_validation_demo.html`.

`examples/node/example.mjs` is the Node version and `examples/ladder/` builds
connected persistence diagrams end to end.

## Testing

```bash
npm test                                                        # every suite, after the distances copy check

node scripts/run_test_files.mjs test/cech.test.mjs              # Čech complex
node scripts/run_test_files.mjs test/delaunay_cech.test.mjs     # Čech persistence on the Delaunay–Čech complex
npm run test:ellipsoid                                          # Rips-type ellipsoid complex
npm run test:ellipsoid-cech                                     # ellipsoidal Čech complex (true nerve)
node scripts/run_test_files.mjs test/wing.test.mjs              # 2D wing complex (flag / Rips-type)
node scripts/run_test_files.mjs test/box.test.mjs               # box filtration (nerve, step-quantized)
node scripts/run_test_files.mjs test/kfold.test.mjs             # order-k Delaunay mosaic
node scripts/run_test_files.mjs test/witness.test.mjs           # Euclidean witness complex
node scripts/run_test_files.mjs test/distance.test.mjs          # diagram distances
node scripts/run_test_files.mjs test/representations.test.mjs   # landscapes, images, Betti curves
node scripts/run_test_files.mjs test/readme_examples.test.mjs   # every js example of this manual, as written

# Coverage of the TypeScript (c8 + source maps; reports src/*.ts)
npm run coverage
```

`scripts/run_test_files.mjs` runs each file as `node <file>`, in a process of
its own, and prints the files' reports in the order given. The scripts do not
use Node's built-in test-runner command: its parent can fail a file with "Unable to deserialize
cloned data" on Node 22 and on Node 24 before 24.18.0 (the script's header
has the cause). A test that fails if one returns is in
`test/run_test_files.test.mjs`.

## Technical details

### WASM module size

`dist/tda.wasm`, the module of every function except the commutative ladders,
is about 2.3 MB (about 0.9 MB gzipped); the ladder engine,
`dist/ladder/tda_ladder_bg.wasm`, is about 0.19 MB. Both are built with Rust
1.98.1, wasm-bindgen 0.2.129 and Binaryen 132 in release mode.

### Speed

Speed was measured as whole pipelines (input to last output) on one Apple M2
Ultra, with Node 24 and one numerical thread, against the fastest measured
configuration of each other package that gives the same outputs. Dates:
2026-10-20 and 2026-10-21. Two sizes of each pipeline have been run, the
smallest ("S") and a middle one ("M"); larger sizes have not.

| Pipeline | S: size, result | M: size, result |
|---|---|---|
| Rips persistence, persistence image and landscape | 200 points: 5.58× faster than GUDHI (Python) | 1,000 points: 3.25× faster than GUDHI (Python) |
| Alpha complex and ten H2 volume-optimal cycles | 10,000 points: 4.41× faster than HomCloud (PHTrees) | 100,000 points: 1.97× faster than HomCloud (PHTrees) |
| Cubical persistence, Betti curve and image, T construction | 512 × 512: 5.08× faster than GUDHI; 64³: 11.9× faster | 2048 × 2048: 5.57× faster; 128³: 8.11× faster |
| The same, V construction | 512 × 512: 10× faster than GUDHI | 2048 × 2048: 11.9× faster |
| Diagram distances (bottleneck, Wasserstein 1 and 2) | n = 50: 5.35× faster than GUDHI (CGAL bottleneck, POT Wasserstein) | n = 200: 5.29× faster |
| Dynamic Rips zigzag | n = 200: 2.58× faster than GUDHI (C++) | n = 1,000: 6.02× faster than Dionysus |
| Full Čech complex | n = 10: 1.51× faster than GUDHI (C++) | n = 200: **1.28× slower** than GUDHI (C++) |

Some single stages are slower than the fastest other package: the cubical
persistence of an image in the T construction (1.72× slower than GUDHI at
512 × 512, 1.69× at 2048 × 2048), the Rips construction inside the zigzag
pipeline (2.7× slower than GUDHI (C++) at n = 200, 2.3× at n = 1,000), and the
volume-optimal cycles at 100,000 points (1.23× slower than HomCloud). The
**[benchmark report](docs/BENCHMARKS.md)** gives every row with its baseline and
time, the method, what was checked, and what these numbers do not show (other
sizes, machines, browsers or thread counts).

### Architecture

```
┌──────────────────────────────────────────┐
│   JavaScript / TypeScript application    │
├──────────────────────────────────────────┤
│   TypeScript API (src/*.ts)              │
│   ├── @topolab/tda: load, checks,   │
│   │   diagrams, Betti numbers            │
│   └── @topolab/tda/ladder ──────────┼──► ladder.wasm (ladder/, Rust)
├──────────────────────────────────────────┤
│   wasm-bindgen bindings, tda.wasm        │
│   (rust/tda-wasm: checks, results)       │
├──────────────────────────────────────────┤
│   Rust engines                           │
│   ├── tda-core: complexes (Rips, alpha,  │
│   │   Čech, Delaunay–Čech, witness,      │
│   │   order-k mosaic, coupled alpha,       │
│   │   ellipsoid, wing, box, cubical),    │
│   │   triangulations, persistence,       │
│   │   zigzag, representatives,           │
│   │   volume-optimal cycles, landscapes, │
│   │   images, Betti curves, distances:   │
│   │   bottleneck, Wasserstein            │
│   │   (@topolab/ot's code)               │
│   └── musl-math: exp, log, pow, hypot    │
└──────────────────────────────────────────┘
```

### Geometry kernel

`rust/tda-core` holds the geometry:
minimal enclosing balls ([38](https://topolab.ai/tda/docs/references/#welzl-1991)), power spheres, weighted alpha filtration
values, the Čech and Delaunay–Čech complexes, farthest-point subsampling, the
weak witness complex, the Rips-type ellipsoid complex, the ellipsoidal Čech
complex (the nerve over the same ellipsoids), a 2D wing complex (flag /
Rips-type, never a nerve), the box filtration (a nerve, by Helly for boxes),
the order-k Delaunay mosaic and the chromatic and coupled alpha complexes. The weighted regular
triangulations, in 3D and in the plane, are the Rust core's
(`rust/tda-core/src/triangulation`: exact predicates and Simulation of
Simplicity, Geogram's tie rule in 3D and a consistent one in 2D), and so are the
order-k mosaic's exact signs (`exact.rs`). The box filtration touches neither,
being pure interval arithmetic.

Arithmetic is double precision, so near-degenerate input carries rounding; exactly degenerate input
(coplanar, collinear, coincident) is routed to explicit lower-rank code paths.
Alpha, Čech, sampling and witness are pinned to fixtures generated from the
old CGAL-backed binary (`rust/tda-core/tests/fixtures/alpha_native/cgal_alpha.tsv`,
`cech_dcech/recorded.txt`, `geometry_witness/witness_cgal.txt`). The two ellipsoid complexes have
no CGAL-backed predecessor to record: their birth radii come out of iterative
solvers, so bit-exact pinning across compilers is neither achievable nor
meaningful, and they are gated instead on independent verifiers plus
reductions to code that is oracled. The Rips-type one uses a K-function
sign-change verifier plus agreement with two external implementations
(reasoning in `rust/tda-core/tests/fixtures/ellipsoid/gen_ellipsoid_fixture.py`); the Čech one uses an
independent primal verifier applied to every simplex of a real complex, the
source paper's own printed Section 2.4 number, and the isotropic reduction to
the Čech complex. The wing complex and the box filtration have no such oracle; they are pinned to independent
oracles in `rust/tda-core/tests/wing_oracles.rs` and
`rust/tda-core/tests/box_oracles.rs`.
The box filtration's oracles are an arrangement-vertex enumeration of its
expansion objective and an all-subset nerve simulator that never uses the Helly
shortcut.

**Precision.** The triangulation *combinatorics* are decided by exact
predicates (the Rust triangulation's, which scales the sites by a power of
two so that its signs stay exact far beyond the range where Geogram's
overflowed). Filtration *values* are computed in double precision, and
degeneracy is detected by relative tolerance rather than by an exact kernel, so
values carry rounding in the last few bits. This is the same class of caveat
the old `CGAL::Epick_d` build had, not a regression from it.

**Order.** Every builder lists its simplices in the documented order (see
[Complexes](#complexes)), a function of the set of simplices and their
values; cubical cells come in bitmap order. Which simplices a builder returns
can still depend on the triangulation, as below.

**Reproducibility.** For input in general position the output is reproducible:
the same simplices, order and values on every call (measured: 40/40 random
double-precision clouds of 20–220 points). The triangulations are functions
of their input on all input (exact predicates, ties broken by a consistent
symbolic perturbation with a fixed priority; of the points at one position
the heaviest is the vertex, the smallest index on a tie), so the weighted
alpha, Delaunay–Čech and k-fold builders are reproducible bit for bit,
cospherical and cocircular lattices and duplicate points included.

### Memory

The main and ladder modules declare a **4 GiB** maximum (65,536 wasm pages).
A declared maximum
is an address-space bound, not a promise that a browser or device can supply it.
Desktop acceptance checks cover installed Chrome/Edge, Playwright Firefox/WebKit
and real macOS Safari. iOS 27.1 Simulator Safari can load the same module and
run small calls. In the million-point 3D alpha check it refuses expansion after
reaching 2,581,528,576 bytes (2.40 GiB): `TOO_LARGE` reports that reached size
and the next small call works.
Physical iOS devices have not been measured. Rust's separate single-allocation
ceiling remains 2,147,483,647 bytes.

Maintainer large-memory acceptance tests (opt-in, commit up to 4 GiB):

```sh
npm run build
TDA_TEST_4GIB=1 node scripts/run_test_files.mjs test/memory_4gib.test.mjs
npm run test:browser -- --browsers chrome,firefox,webkit,edge --targets direct --memory-4gib
npm run test:browser:apple -- --targets direct --memory-4gib
```

- Every result is a copy made when the call returns: typed arrays that own no
  wasm memory. Nothing needs to be freed, and the root and `/ladder` entry
  points return no handles. The one exception is the
  experimental `prepareComplex` (`@topolab/tda/experimental`), whose
  handle holds a native snapshot until `dispose()` or `unload()`; see
  [Prepared complexes](#prepared-complexes-topolabtdaexperimental-experimental).
- Inside a call, Rust frees what it allocated; every argument is copied in
  and every result copied out, and the TypeScript layer creates nothing to
  delete.
- wasm memory grows on demand and never shrinks; `unload()` drops the module
  so that the whole memory can be reclaimed.

## Project structure

```
tda-wasm/
├── src/
│   ├── index.ts                   # @topolab/tda: the public entry point
│   ├── load.ts                    # load, unload, isLoaded, version; calls into the module
│   ├── memory.ts # capacity-error interfaces
│   ├── source.ts                  # what load() accepts, compiled to a WebAssembly.Module
│   ├── check.ts                   # argument checks (TypeError, RangeError)
│   ├── types.ts                   # Complex, Diagram, Grid, Scale, …
│   ├── complex.ts                 # the builders and their …Persistence functions
│   ├── persistence.ts             # persistence, Rips, cubical, zigzag, volume-optimal cycles
│   ├── vineyard.ts                # vineyard: classes followed through a homotopy
│   ├── prepared.ts                # prepareComplex, the native snapshot handle
│   ├── two_parameter.ts           # two-parameter persistence: presentations, Betti numbers, line barcodes, coarsening
│   ├── arrangement.ts             # augmentedArrangement, the native augmented arrangement handle
│   ├── rivet_input.ts             # parseRivetInput, rivetPresentation: RIVET's input files
│   ├── diagram.ts                 # Betti numbers, landscapes, images, distances
│   ├── diagram_of.ts              # engine pairs to per-dimension diagrams
│   ├── flat.ts                    # pointCloud, materialize, flatten
│   ├── ladder.ts                  # @topolab/tda/ladder
│   ├── experimental.ts            # @topolab/tda/experimental (may change in any release)
├── dist/                          # build outputs (not committed)
│   ├── tda.wasm, pkg/tda_wasm.js  # the module and its wasm-bindgen glue
│   ├── ladder/                    # the ladder engine (wasm-bindgen)
│   └── *.js, *.d.ts               # the compiled TypeScript API
├── rust/
│   ├── tda-core/                  # the Rust engines (the crate topolab-tda)
│   ├── tda-wasm/                  # the module's bindings (wasm-bindgen)
│   ├── tda-ladder-wasm/           # the ladder module's bindings (→ ladder.wasm)
│   ├── musl-math/                 # musl's exp, log, pow, hypot in Rust
│   └── musl-math-oracle/          # musl-math against recorded results of musl
├── test/                          # node:test suites and the recorded fixtures
├── benchmarks/                    # timings and comparisons
├── demos/, examples/              # demos and usage examples
├── scripts/                       # build scripts, generators, checks
└── docs/                          # design notes, migration, references
```

## Contributing

See [CONTRIBUTING.md](CONTRIBUTING.md) for the build and test commands and the
oracle and fixture rules. Report security issues as described in
[SECURITY.md](SECURITY.md), not in public issues.

## References and citation

- [GUDHI Library](https://gudhi.inria.fr/): the reference C++/Python TDA library
- [wasm-bindgen](https://github.com/wasm-bindgen/wasm-bindgen): Rust to JavaScript bindings for WebAssembly
- [Geogram](https://github.com/BrunoLevy/geogram): the regular triangulations follow its conventions
- [Persistent homology](https://en.wikipedia.org/wiki/Persistent_homology): background

The papers behind each algorithm are listed in [docs/REFERENCES.md](docs/REFERENCES.md). To cite this
software itself, use [CITATION.cff](CITATION.cff) (also readable via GitHub's
"Cite this repository" button). Cite the papers listed there for the original research the
package implements.

## License

**MIT**: see the LICENSE file.

Full attribution for all bundled libraries is in
[THIRD_PARTY_LICENSES.md](THIRD_PARTY_LICENSES.md).

Collinear alpha inputs use exact integer hull predicates outside the safe
expansion range, including extreme finite coordinate scales.

## WebAssembly allocation failure and recovery

Every engine call is guarded, main-module and ladder calls alike.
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

Where a scaling model is available, `details.estimatedMaxInput` is a rounded-down
fresh-instance estimate, labelled by `estimateUnit` and (for grids/matrices)
`estimatedInputShape`. `estimateMethod` states the scaling law, failed-request scaling,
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
materialization errors retain their existing contracts.
The wasm allocator record is for single-threaded, unshared-memory builds.

## Input size limits

These are measured largest successful calls, not guaranteed limits. The 2026-10-19 4 GiB check reruns the 2026-10-17 capacity benchmark memory-limited rows on the 4 GiB default in Node v24.4.0, Chrome for Testing and Playwright WebKit on Apple M2 Ultra, macOS arm64. It starts at each previous largest success and doubles to the first stop, with fresh processes and the same inputs, parameters, 60 second call / 300 second setup budgets. One lane per runtime may run concurrently. Three one-minute load readings below 18 gate each attempt; a load of 18 or higher during the attempt discards it. Rips cocycles, diagram bottleneck/Wasserstein, and all native columns retain the 2026-10-17 capacity benchmark measurements: their non-memory caps/timeouts or native build did not change. Cubical size is side length; diagram-distance size is pairs per diagram.

iOS 27.1 Simulator Safari loads the 4 GiB module, runs small calls, and refuses the million-point 3D alpha workload after reaching 2,581,528,576 bytes (2.40 GiB) in this run. The `TOO_LARGE` error reports the memory actually reached in `limitBytes` and the 4 GiB declaration in `declaredMaxBytes`; the next small call works. This is not a physical-device capacity table or an exact iOS ceiling.

| Workload and parameters | Node 24 | Chrome | WebKit | Native Rust |
|---|---:|---:|---:|---:|
| ripsPersistence, points uniform in the unit cube [0,1]^3, maxDim 1, maxEdgeLength omitted (Infinity), coeff 2 | 8192 | 8192 | 8192 | 16384 |
| ripsPersistence, dense Euclidean distance matrix of an independent uniform unit-cube cloud [0,1]^3, maxDim 1, maxEdgeLength omitted (Infinity), coeff 2 | 8192 | 8192 | 8192 | 8192 |
| ripsPersistence, unit cube [0,1]^3, maxDim 1, maxEdgeLength omitted (Infinity), coeff 2, representatives { kind: 'cocycles' } (dims 0 and 1) | 4096 | 4096 | 4096 | 4096 |
| alphaPersistence, unweighted, points (x, y, 0) with (x, y) uniform in the unit square, no cutoff, coeff 2. The public function requires dimension 3 | 4194304 | 4194304 | 4194304 | 10000000 |
| alphaPersistence, weights uniform in [0, 0.01), points (x, y, 0), no cutoff, coeff 2 | 16777216 | 16777216 | 16777216 | 10000000 |
| alphaPersistence, unweighted, points uniform in the unit cube [0,1]^3, no cutoff, coeff 2 | 1048576 | 1048576 | 1048576 | 2097152 |
| alphaPersistence, weights uniform in [0, 0.01), points uniform in the unit cube [0,1]^3, no cutoff, coeff 2 | 8388608 | 8388608 | 8388608 | 10000000 |
| cechPersistence, points uniform in the unit square [0,1]^2, maxRadius Infinity, maxSimplexDim 1, coeff 2. In dimension 2 this is the Delaunay-Cech persistence | 4194304 | 4194304 | 4194304 | 10000000 |
| cechPersistence, points uniform in the unit cube [0,1]^3, maxRadius Infinity, maxSimplexDim 3, coeff 2. There is no delaunayCechPersistence export; in dimension 3 this call is the Delaunay-Cech persistence of the whole triangulation | 1048576 | 1048576 | 1048576 | 2097152 |
| orderKDelaunayMosaicPersistence, points uniform in the unit cube [0,1]^3, k 2, maxSquaredRadius omitted (Infinity), maxSimplexDim 2, coeff 2 | 65536 | 65536 | 65536 | 131072 |
| cubicalPersistence, construction 'T' (the default), values uniform in [0,1], shape [side, side]. Size is the side length | 8192 | 8192 | 8192 | 16384 |
| cubicalPersistence, construction 'T' (the default), values uniform in [0,1], shape [side, side, side]. Size is the side length | 256 | 256 | 256 | 256 |
| witnessComplex, witnesses uniform in the unit cube [0,1]^3, landmarks = max(4, min(n, round(sqrt(n)))), maxAlphaSquare 0.05, maxSimplexDim 1 | 1048576 | 1048576 | 1048576 | 1048576 |
| zigzagPersistence, a path on n vertices: insert the vertices, insert the n-1 edges, remove the edges in reverse, remove the vertices in reverse. Every operation has a value equal to its index. Size is n | 4194304 | 4194304 | 4194304 | 10000000 |
| volumeOptimalCycles, dim 2, the single longest finite H2 pair of the unweighted 3D alpha complex of a unit-cube cloud (ties: smaller birth, then smaller death). Building that complex is setup, outside the 60 s call budget. Size is the number of points | 1048576 | 1048576 | 1048576 | 2097152 |
| diagramBottleneck of two diagrams, each n finite pairs, birth uniform in [0,1], death = birth + 0.05 + 0.95 * uniform. Size is n | 16384 | 16384 | 16384 | 32768 |
| diagramWasserstein of the same two-diagram generator, order 2, internalP omitted (Infinity). Size is n pairs on each side | 2048 | 2048 | 2048 | 2048 |


Next tested size and stop by runtime. The 4 GiB check's memory refusals are `TOO_LARGE` with a usable next small call; retained rows of the capacity benchmark are labelled by their original stop:

| Workload | Node next size / stop | Chrome next size / stop | WebKit next size / stop | Native next size / stop |
|---|---|---|---|---|
| Rips points | 16384 TOO_LARGE | 16384 TOO_LARGE | 16384 TOO_LARGE | 32768 timeout at 60000 ms |
| Rips dense distance matrix | 16384 TOO_LARGE | 16384 TOO_LARGE | 16384 TOO_LARGE | 16384 timeout at 60000 ms |
| Rips cocycles | 8192 refusal: dimension 1 cohomology exceeded 256 MiB | 8192 same refusal | 8192 same refusal | 8192 same refusal |
| Alpha 2D unweighted | 8388608 timeout at 60 s | 8388608 timeout at 60 s | 8388608 timeout at 60 s | ceiling 10000000; returned ok |
| Alpha 2D weighted | 33554432 TOO_LARGE | 33554432 TOO_LARGE | 33554432 TOO_LARGE | ceiling 10000000; returned ok |
| Alpha 3D unweighted | 2097152 TOO_LARGE | 2097152 TOO_LARGE | 2097152 TOO_LARGE | 4194304 timeout at 60000 ms |
| Alpha 3D weighted | 16777216 TOO_LARGE (see "Checked WebAssembly capacity overflow") | 16777216 TOO_LARGE | 16777216 TOO_LARGE | ceiling 10000000; returned ok |
| Cech 2D | 8388608 TOO_LARGE | 8388608 TOO_LARGE | 8388608 TOO_LARGE | ceiling 10000000; returned ok |
| Cech 3D | 2097152 TOO_LARGE | 2097152 TOO_LARGE | 2097152 TOO_LARGE | 4194304 timeout at 60000 ms |
| order-k Delaunay mosaic | 131072 timeout at 60 s | 131072 timeout at 60 s | 131072 timeout at 60 s | 262144 timeout at 60000 ms |
| Cubical 2D | 16384 TOO_LARGE | 16384 TOO_LARGE | 16384 TOO_LARGE | 32768 timeout at 60000 ms |
| Cubical 3D | 512 TOO_LARGE | 512 TOO_LARGE | 512 TOO_LARGE | 512 timeout at 60000 ms |
| Witness complex | 2097152 timeout at 60 s | 2097152 timeout at 60 s | 2097152 timeout at 60 s | 2097152 timeout at 60000 ms |
| Zigzag | 8388608 JavaScript heap OOM (process abort) | 8388608 TOO_LARGE | 8388608 TOO_LARGE | ceiling 10000000; returned ok |
| Volume optimal cycles | 2097152 TOO_LARGE during setup | 2097152 TOO_LARGE during setup | 2097152 TOO_LARGE during setup | 4194304 timeout at 60000 ms |
| Diagram bottleneck | 32768 timeout at 60000 ms | 32768 timeout at 60000 ms | 32768 timeout at 60000 ms | 65536 timeout at 60000 ms |
| Diagram Wasserstein | 4096 refusal: cost entries exceed the 16,777,216-entry budget | same | same | same |

At 16,777,216 weighted 3D alpha points, all three runtimes refused with `TOO_LARGE` (the first run of this table recorded an internal `Error` there; the capacity-overflow check described below fixed it). Most of these points are hidden, and room is now made for the cells of the others only: Node 24 returns their diagram. At 8,388,608 zigzag vertices given as caller-built objects, Node exhausts its default JavaScript heap and aborts the process; Chrome and WebKit instead reach a wasm `TOO_LARGE` refusal, and the packed-record form refuses with `TOO_LARGE` in all three. Host termination is outside the instance-recovery contract. Node's witness result at 1,048,576 points took 58.6 seconds; its former stop was a timeout, so that changed measured size is not evidence of a memory-caused speed gain.

A 4 GiB declaration does not remove Rust's 2,147,483,647-byte single-allocation ceiling, algorithm-specific caps, JavaScript heap limits or the 60 second measurement budget. `TOO_LARGE` describes an allocation refusal and recovers a trapped instance; it cannot recover an OS kill or host termination. Reached-memory diagnostics are an observed budget, not a promise that a retry fits. Native results and stop conditions remain those of the 2026-10-17 capacity benchmark.

Run large calls in a Web Worker so a long synchronous computation does not freeze the page. A worker keeps the page responsive; it does not increase the memory available to WebAssembly.


### Checked WebAssembly capacity overflow

Large up-front vector reservations, repeated buffers, resizes and known-length
collections check their byte count before Rust constructs a wasm32 Layout.
The arithmetic is wide before multiplication or narrowing. A refusal records
requested bytes, alignment, phase and committed pages without allocating, then
uses the existing instance-recovery path. It reports `RangeError` with
`code: 'TOO_LARGE'`, `details.capacityOverflow: true`, and the single-allocation
ceiling of 2,147,483,647 bytes as `limitBytes` (or a lower declared module maximum).
`declaredMaxBytes` still identifies the module maximum. Amortized reserves also
check the capacity Vec would request after doubling. A buffer that grows past
that ceiling where the package does not check its expansion is refused by Rust's
standard library before any allocation, without its size. A panic hook in the
main and ladder modules records it, and it is reported the same way, with
`details.capacityOverflow: true` and `requestedBytes` 2,147,483,648, the
smallest size refused; the message says `at least 2.00 GiB requested`. Unknown
traps with neither record remain internal errors. Existing native allocation
calls and numerical fixtures are unchanged; native infallible OOM may still
abort.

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

With the 4 GiB check's exact coordinates, 16,777,216 unweighted 3D alpha points refuse
a 3,758,096,384-byte Delaunay cell buffer as `TOO_LARGE`. The 8,388,608-vertex
zigzag path also refuses with `TOO_LARGE` when passed as packed records, without
the 4 GiB check's caller-side unpacking. Checks in Node verify both refusals and
a working next small call. These are behavior checks,
not a new capacity sweep or a physical-device claim.

### Diagram matching inputs

First persistence diagram D and second persistence diagram E. Rust names these arguments `dgm1` and `dgm2`, respectively.

### Geometry and ladder arguments

Supply one normal vector per point, or a neighbour count k for estimating normals. Rust receives the count as [k]. For example, use `normals: [1, 0, 0, 1, -1, 0]` for three points or `normals: 2` for a fit. Rust takes `&[1., 0., 0., 1., -1., 0.]` or `&[2.]`.

The three box diagnostics `descentSteps`, `expansions` and `iterationCapHits` count the following events in order. Number of descent and widening moves, number of box expansion subproblems solved, and number of subproblems that reached the iteration limit.

Homology degree q in H_q. Ladder options call this `dim` or `q`. Rust’s `LadderFiltration::dim` gives simplex dimension.

Maximum wing scale ε, inclusive. This is `maxEpsilon` in TypeScript, `max_epsilon` in Python and `max_eps` in Rust.

The mosaic diagnostics report these three counts in order. Number of mosaic cells before filtering and splitting, including vertices. Number of octahedra split into tetrahedra. Number of 4-rhomboids found.

Rust pair indexes the full pair vector. TS pairIndex and Python pair_index index the pairs within the representative’s homology degree. Consecutive simplex offsets delimit coefficient entries and consecutive vertex offsets delimit vertex IDs.

Indices of the cells that create and destroy each class along the vine. For simplicial vineyards these index simplices. For cubical vineyards they index cubical cells. Unpaired indices use `u32::MAX` in Rust and −1 in the bindings.

A matched pair identifies entries in a diagram matching. Rust exposes `distances::MatchedPair` and `distances::DistanceError` in TDA and `persistence::Pair` and `OtError` in OT. See [30](https://topolab.ai/tda/docs/references/#kerber-morozov-and-nigmetov-2017), §2.

### Zigzag endpoints

Index pairs use operation indices, with the destruction operation excluded. Rust stores (degree, start, end) with −1 for persistence after the final operation. Bindings group by degree and use +∞. Optional value pairs use ordered filtration endpoints and omit zero lengths.

Optional box extents at each step, including step zero. For each box store the lower coordinates followed by the upper coordinates.

### Arrangement and ladder dimensions

Number of two-dimensional cells (faces) in the line arrangement. The distinct barcode templates have a separate count.

Dimension vector on CL(n), one dimension per vertex, indexed by (row − 1)n + column − 1.

For the Rips vineyard, keep an edge if its minimum length over all frames is at most the limit. Different edges may qualify in different frames. Evaluate retained simplices at their full frame values.

Maximum simplex dimension d. The construction keeps the d-skeleton. Homology below d has the needed cofaces. For a limit that applies only to the output, `maxDim` gives the maximum homology degree.

### Projection onto a lower-dimensional space

Try the least-squares line, then plane, for full-rank input. Accept displacement up to the relative tolerance times the greatest distance from the centroid. Report rank and maximum displacement in input units.

### Repeated queries and geometry

`prepareComplex` (Python `prepare_complex`) creates a `PreparedComplex`. A validated, reusable copy of a filtered complex for repeated persistence queries. Each query reruns the reduction. See [7](https://topolab.ai/tda/docs/references/#canova-et-al), Definition 1.4.

The minimal intersection radius (MIR) is the smallest radius at which the ellipsoids have a common point. The Rust `mir` and `mir_with` certificate endpoints are in radius units r. See [22](https://topolab.ai/tda/docs/references/#giunti-hill-and-ye), §§1–2.

`boxFiltration` (Python `box_filtration`) builds a box filtration with the point cover, starting with one box per input point. See [2](https://topolab.ai/tda/docs/references/#alvarado-gupta-and-krishnamoorthy), §2.

Cubical and Rips vineyards track persistence pairs by interpolating cell filtration values linearly between frames on a fixed complex. See [9](https://topolab.ai/tda/docs/references/#cohen-steiner-edelsbrunner-and-morozov-2006), §§3–4.

### Commutative ladders

For the connected persistence diagram (cPD), see [26](https://topolab.ai/tda/docs/references/#hiraoka-nakashima-obayashi-and-xu-2023), Definitions 4.2 and 4.7 and §6. δ̃ on a one-row interval gives the corresponding diagram multiplicity. See Definition 4.5 and Proposition 4.6. The course describes the traversal. `CpdRecordMeta` describes the data saved with the cPD. The versioned record uses an exclusive right endpoint, one greater than the last included column.

`CLnIndecomposable` (Rust `ClnIndecomposable`) is an indecomposable representation of the equioriented commutative ladder CL(n). This catalogue covers 1 ≤ n ≤ 4. See [18](https://topolab.ai/tda/docs/references/#escolar-and-hiraoka-2016), §3 and [26](https://topolab.ai/tda/docs/references/#hiraoka-nakashima-obayashi-and-xu-2023), Remark 6.1.
