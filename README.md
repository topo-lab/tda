# @topolab/tda-wasm

Topological data analysis in WebAssembly for the browser and Node.js: the
complexes, persistence computations and diagram functions of the Features
table, in this package's own Rust (`rust/`: every builder, the regular
triangulations and exact predicates, the persistence engines, the diagram
distances of `@topolab/ot-wasm`, the representations and the Mapper graph)
in one module built with wasm-bindgen, and commutative ladders in a second
module. Since 2026-10-16 the module has no C++. No GUDHI header is compiled into the module;
one source file, `rust/tda-core/src/geometry/sampling.rs`, is an edited port of GUDHI's
farthest-point sampling (MIT, with GUDHI's notice). Otherwise GUDHI, like
ripser.py, CubicalRipser, Dionysus and CGAL, is a development-time oracle the
tests compare against.

> **Note:** This package is independent of GUDHI, a project of
> [Inria](https://gudhi.inria.fr/), and is not affiliated with or endorsed by
> the GUDHI team. Licensed **MIT** (see [License](#license)).

Version 0.3.0 changed the whole API: [Migrating from 0.2](#migrating-from-02)
and [`docs/MIGRATION-0.3.md`](docs/MIGRATION-0.3.md) map every 0.2 call to its
replacement.

## Features

| Feature | Status | Backend | Notes |
|---------|--------|---------|-------|
| **Alpha complex** | Stable | Rust (`rust/tda-core/src/alpha`, on the Rust triangulation) | `alphaComplex`, `alphaPersistence`: points in 3D, unweighted or weighted (the `weights` option, squared radii), over an exact regular (weighted Delaunay) triangulation; GUDHI's filtration algorithm reimplemented without CGAL. Simplices in the documented order since 0.3 (the same simplices and values as 0.2's simplex-tree order) |
| **Persistent homology** | Stable | Rust core + own reducer | `persistence(complex, { coeff })` of any explicit complex given as typed arrays (closed and monotone, checked and put in the documented order by the Rust core; no simplex tree), and each builder's `…Persistence` function, reduced by this package's (co)homology reducer with clearing: GUDHI's diagram, every value bit. Coefficient fields `Z/p` for every prime `p` up to 2^31 − 1 |
| **Cubical complex** | Stable | Rust core + own reducer | `cubicalComplex`, `cubicalPersistence` of an image or volume `{ values, shape }` in NumPy's axis order, up to 16 axes. Cells with GUDHI's bitmap numbering, values and order, as typed arrays, without building a bitmap (a cell whose smallest top cells carry both -0 and +0 is at -0). Persistence of 2D and 3D grids (T-construction) by the Rust core (union-find with Alexander duality, H1 of volumes over Z/p), other dimensions by the reducer on the Rust core's cells. Same diagrams as GUDHI's bitmap |
| **Vertex cubical persistence** | Experimental | Rust core | `cubicalPersistence(image, { construction: 'V' })`: 2D V-construction (values on vertices, lower star), H0 and H1 by union-find on the primal grid and its planar dual. No 3D |
| **Zigzag persistence** | Stable | Rust core | `zigzagPersistence(ops)` with `insertOp` and `removeOp`: bars on operation indices, and on the operations' values when every operation has one. One engine, the FastZigzag conversion (Dey–Hou 2022): the zigzag becomes one ordinary filtration of a cone complex, reduced over Z/2 by this package's persistent cohomology. Since 2026-10-11 the C++ engine's Rust port (`rust/tda-core/src/zigzag.rs`), with the same pairs, order, value bits and JavaScript error texts. The C++ engine and reducer were the oracles in test/native until 2026-10-16 and are on the branch `archive/cpp` since; their recorded outputs stay (`rust/tda-core/tests/fixtures/zigzag/`). Input that is not a zigzag of cell complexes (a face missing, a cell inserted twice, a face removed before its coface; values that are not monotone or are NaN) is refused with a `RangeError` naming the operation. Pinned bar for bar against the barcodes GUDHI's `Zigzag_persistence` gave before it was removed, and against Dionysus 2 on 24 sequences with true removals and reinsertions. See `docs/ZIGZAG_BACKEND.md` |
| **Čech complex** | Stable | Rust (`rust/tda-core/src/geometry`, `rust/tda-core/src/alpha`) | `cechComplex`: the full Čech complex in any dimension, radii from Welzl minimal enclosing balls. `cechPersistence` computes, for points in dimension 1 to 3, on the **Delaunay–Čech complex** (`delaunayCechComplex`): the same diagram (Bauer–Edelsbrunner 2017; bit for bit against the full complex in general position, within a few ulps where the input's ties are not exact in double precision) from a far smaller complex: 41,718 simplices instead of 1,994,733 for 2,000 points on a noisy torus at radius 0.15. Above dimension 3 it computes on the full complex. Delaunay–Čech simplices in the documented order since 0.3 |
| **Ellipsoid complex (Rips-type)** | Experimental | Rust (`rust/tda-core/src/ellipsoid`) | `ellipsoidRipsComplex`, `ellipsoidRipsPersistence`, `ellipsoids`: a **flag complex** (Rips-type), not a nerve, which is what the source paper builds and says it builds. Anisotropic ellipsoids from local PCA, per [arXiv:2408.11450](https://arxiv.org/abs/2408.11450). 2D and 3D only. Values on the edge-length scale. The nerve over the same ellipsoids is the next row |
| **Ellipsoidal Čech complex** | Experimental | Rust (`rust/tda-core/src/ellipsoid`) | `ellipsoidCechComplex`, `ellipsoidCechPersistence`: a **true nerve** (ellipsoidal Čech). Ellipsoids are convex, so every subfamily intersection is convex, the cover is good at every radius and the nerve lemma applies: this complex is homotopy equivalent to the union of the growing ellipsoids at every scale. Per-simplex minimal intersection radius, per [arXiv:2606.01548](https://arxiv.org/abs/2606.01548). Same ellipsoids as the row above; 2D and 3D only. Values on the radius scale (half the Rips-type values; 0.2 reported twice the radius), cutoff `maxRadius` |
| **Wing complex** | Experimental | `rust/tda-core/src/wing` | `wingComplex`, `wingPersistence`, `wings`: a 2D **flag complex (Rips-type)**, never a nerve. Implementation in this repository of Weng–Zhao 2026 (doi:10.3934/math.2026034). Analytic pair births. `wings` returns the wings themselves, including the normals the builder estimated, so a renderer never re-estimates them. 3D is open research and is not implemented |
| **Box filtration** | Experimental | Rust (`rust/tda-core/src/boxes.rs`) | `boxFiltration`, `boxFiltrationPersistence`: the 2D/3D **nerve (= flag, by Helly for boxes)** of a cover by grown axis-aligned boxes; step-quantized filtration. Implementation in this repository of [arXiv:2404.05859](https://arxiv.org/abs/2404.05859). Bar endpoints are multiples of the step size: a resolution you choose, not noise. No LP solver: the paper's growth program is solved in closed form |
| **k-fold cover complex** | Stable | Rust (`rust/tda-core/src/kfold`, on the Rust triangulation and predicates) | `kFoldCoverComplex`, `kFoldCoverPersistence`: **exact (order-k Delaunay nerve).** The order-k Delaunay mosaic filtered by the squared radius function; its persistence equals the multicover persistence of `{x : \|B(x,r) ∩ X\| ≥ k}` exactly (Edelsbrunner–Osang "Almost Nerve" lemma), so no approximation tag applies. 3D, unweighted points only; coincident and exactly cospherical input (unjittered lattices from k = 2 on) is refused, not degraded. Input cospherical only to within double precision (the Explorer's 100-point sphere at k ≥ 4) is answered by an exact O(n⁵) fallback, at most 128 points, reported as `diagnostics.usedExactFallback` |
| **Coupled alpha complex (2D)** | Experimental | Rust (`rust/tda-core/src/coupled_alpha`) | `coupledAlphaComplex`: the **true nerve** of a planar two-colour cloud (Reani–Bobrowski, [arXiv:2105.08113](https://arxiv.org/abs/2105.08113), Definition 3.1): each point's closed ball cut by its own colour's Voronoi cell, squared-radius values. The colour-0 subcomplex is the survivors' own alpha complex and the whole complex has the homotopy type of the union of all the balls, so one call gives both rows of a survivor-to-original commutative ladder (`@topolab/tda-wasm/ladder`). A bounded solver written in this repository: at most 24 points, simplices up to dimension 3, floating point with a 1e-12 relative tolerance. See `docs/COUPLED_ALPHA_2D.md` |
| **Euclidean witness complex** | Experimental | Rust (`rust/tda-core/src/geometry`) | `witnessComplex`: the *weak* (relaxed) witness complex only, written from the definitions (de Silva–Carlsson 2004, relaxed as in Boissonnat–Guibas–Oudot 2009): GUDHI `Euclidean_witness_complex` semantics, the same complex wherever the landmarks agree; the strong variant is not implemented. Landmarks by deterministic farthest-point sampling (fixed starting index, an exact tie to the smallest index), not random |
| **Bottleneck distance** | Stable | Rust (`rust/ot-diagram`) | `diagramBottleneck(D, E)`: the exact bottleneck distance between the pairs of one homology dimension, with an optimal matching (augmenting paths over a k-d tree). The code of `@topolab/ot-wasm`'s ot-core, copied verbatim (`rust/ot-diagram/UPSTREAM.json` records the commit and each file's SHA-256), so both packages give the same values and messages |
| **Rips complex** | Experimental | Rust core | `ripsComplex(points or { distances }, { maxEdgeLength, maxSimplexDim })` builds the complex in the Rust core by clique enumeration over a sorted neighbour graph (no simplex tree): GUDHI's `Rips_complex` simplices, every value bit, as typed arrays. `ripsPersistence(points or { distances }, { maxDim, maxEdgeLength, coeff })` computes the diagram directly, without the complex, with GUDHI's values; with the `representatives` option it also returns a representative of every pair: a **cycle** (homology, finite pairs) or a **cocycle** (cohomology, every pair). See `docs/RIPS_REPRESENTATIVES.md`, `WASM_HONESTY.md` |
| **Wasserstein distance** | Stable | Rust (`rust/ot-diagram`) | `diagramWasserstein(D, E, { order, internalP })`: the **exact** q-Wasserstein distance (network simplex on the diagonal-augmented transport problem, `L_internalP` ground metric, `L∞` by default) between the pairs of one homology dimension, with the matching. ot-wasm's ot-core code, copied verbatim as for the bottleneck. No greedy fallback and no limit of 2^24 transport arcs (0.2 had both) |
| **Betti numbers and curves** | Experimental | Rust core | `bettiNumbers(diagram, t)`, `bettiCurve(diagram, grid)`: read off a diagram, by binary search in each dimension's sorted births and deaths |
| **Persistence landscapes** | Experimental | Rust core | `persistenceLandscape(pairs, { grid, layers })`: the landscapes λ₁ … λ_layers sampled at the points you give (not the exact piecewise-linear functions): each pair's tent laid on its run of the sorted points, the k largest kept per point for every level in one pass (selected in one sweep above k = 16). The values of the definition, bit for bit |
| **Persistence images** | Experimental | Rust core | `persistenceImage(pairs, { resolution, bounds, sigma, weightPower })`: Gaussian kernels of the pairs on a `[rows, columns]` grid of (persistence, birth) pixels, each pixel's terms added in the input order of the pairs |
| **Rips representatives** | Experimental | Rust core | `ripsPersistence(points, { representatives })`: `{ kind: 'cycles' }` (default) gives drawable homology cycles for the finite pairs; `{ kind: 'cocycles' }` cohomology cocycles for every pair, as ripser.py's `do_cocycles`. Every representative is checked against the input in `test/rips_representatives.test.mjs`. Not shortest cycles. See `docs/RIPS_REPRESENTATIVES.md` |
| **Volume-optimal cycles** | Experimental | Rust core | `volumeOptimalCycles(complex, { dim, pair })`: the merge-tree method of Obayashi 2018 §5, for **(n−1)-homology** on convex triangulations in Rⁿ only. Clean-room (no HomCloud). Not general-q volume-optimal cycles; not HomCloud parity. See `docs/VOLUME_OPTIMAL_CYCLE.md` |
| **Commutative ladders** | Experimental | Rust → wasm (`ladder/`, `@topolab/tda-wasm/ladder`) | From a ladder filtration (each simplex's entry column in the lower and upper row of CL(n)), over GF(p): the **exact** decomposition of `H_q` on CL(n), n ≤ 4, into indecomposables (on CL(4) its 76: 55 intervals, N1…N21; CL(1)–CL(3) by extension by zero, reported on CL(n)), and on CL(n) the source-sink interval approximation and **connected persistence diagram** as a `topoLab.cpd.v1` record (Hiraoka–Nakashima–Obayashi–Xu, arXiv:2310.03649). Computed by zigzag persistence of subcomplexes only (FastZigzag over GF(p)). Equi-oriented ladders and the ξss assignment only. A WebAssembly module of its own. See `docs/LADDER.md` |
| **Mapper** | Experimental | Rust core (`src/mapper/` checks and record) | `mapper(points, options)` from `@topolab/tda-wasm/mapper`. A second instrument, **not** a filtration: the 1-skeleton of the nerve of a clustered pull-back cover, as a `topolab.mapper.v1` record. No persistence, no bars. Not in the wasm; nothing to load. The nerve depends on the lens, the cover and the clusterer. See `docs/MAPPER_RECORD.md`, `docs/MAPPER_INSTRUMENT.md` |
| **Prepared complexes** | Experimental | Rust core (`src/prepared.ts`, `@topolab/tda-wasm/experimental`) | `prepareComplex(complex)` validates, copies and orders a complex and finds its facets once; the handle's `persistence({ coeff, minPersistence })` then runs only the reduction, with the same arrays as `persistence(complex, opts)`. The one API that returns a handle owning native memory: call `dispose()` (or `unload()`). May change or go away in any release. See `docs/PREPARED-COMPLEX-INVESTIGATION.md` |

## Installation

The source checkout is not published to npm directly: it keeps `"private": true`
to prevent accidental publication.
`npm run prepare:publication` creates a separate reviewed archive for approval;
see [Publication](docs/PUBLICATION.md). Nothing is uploaded by preparation.

### Build from source

**Prerequisites** (the versions CI uses):
- Rust 1.98.1 with the `wasm32-unknown-unknown` target (`rustup target add wasm32-unknown-unknown`): the module (`rust/tda-wasm`) and the commutative-ladder engine (`ladder/`) are Rust, each its own wasm module
- `wasm-bindgen-cli` 0.2.128 (`cargo install wasm-bindgen-cli --locked --version 0.2.128`), and binaryen 132's `wasm-opt` and `wasm-dis` (the module's build checks both versions; the ladder module ships unoptimised without `wasm-opt`)
- Node.js 22 or later (CI tests Node 22 and 24)

No C or C++ compiler and no Emscripten: the repository has no C or C++
since 2026-10-16 (`scripts/check_no_cpp.sh` fails if one comes back). The
C++ oracles of the Rust ports, the native test suite that ran them, the C
ABI crate archive/cpp:rust/tda-core-c and the C++ benchmark harnesses are on the
branch `archive/cpp` (tag `archive/cpp-2026-10-16`); main keeps the
fixtures recorded from them. No GUDHI, Boost, Eigen or CGAL code is
needed. Nothing is vendored:
the Geogram Delaunay PSM was removed on 2026-10-15, when the Rust
triangulations replaced it (its outputs stay as recorded fixtures,
`rust/tda-core/tests/triangulation_geogram.rs`). (GUDHI's
Python package and C++ headers are used by some tests and fixture generators
only; see [THIRD_PARTY_LICENSES.md](THIRD_PARTY_LICENSES.md).)

```bash
git clone https://github.com/topo-lab/tda-wasm.git
cd tda-wasm
npm ci
npm run build    # the TypeScript API, the WebAssembly module, the ladder engine
npm test
```

This compiles the Rust code to WebAssembly (`dist/tda.wasm`, about 1.6 MB,
and its wasm-bindgen glue `dist/pkg/tda_wasm.js`; see
[WASM module size](#wasm-module-size)), the ladder engine to `dist/ladder/`,
and the TypeScript API into `dist/`.

### Using the build in another project

Pack the checkout and install the tarball in your project:

```bash
npm pack                                          # in the checkout: topolab-tda-wasm-0.3.0.tgz
npm install /path/to/topolab-tda-wasm-0.3.0.tgz   # in your project
```

Then `import { load, alphaPersistence } from '@topolab/tda-wasm'`. The
package exports `@topolab/tda-wasm`, `@topolab/tda-wasm/ladder`,
`@topolab/tda-wasm/mapper`, `@topolab/tda-wasm/experimental` (APIs that may
change in any release), the two WebAssembly binaries
`@topolab/tda-wasm/tda.wasm` and `@topolab/tda-wasm/ladder.wasm`, and
`@topolab/tda-wasm/package.json`; no other file of `dist/` is exported.

### Content Security Policy

The module's glue (wasm-bindgen) contains no `eval` and no `Function(`
constructor, so no JavaScript `unsafe-eval` is needed. Compiling WebAssembly
needs `wasm-unsafe-eval` in `script-src`. Allow the worker and asset origins
used by your application.

### Loading the WebAssembly module

Call `await load()` once per thread before the functions that need the module;
until it resolves they throw `Error('@topolab/tda-wasm is not loaded: await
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
- **Otherwise** serve `@topolab/tda-wasm/tda.wasm` yourself and pass its URL,
  or pass the bytes, a `Response` (or a promise of one) or a compiled
  `WebAssembly.Module`: `await load('/assets/tda.wasm')`,
  `await load(fetch(url))`, `await load(bytes)`.

`load` writes nothing to `globalThis`. Calling it again while a load is in
progress or done returns the same promise and ignores the argument; a failed
load is not kept, so a later call can retry. `unload()` drops the module so
that its memory (which wasm never shrinks) can be reclaimed; results already
returned stay valid. `isLoaded()` says whether a load has resolved, and
`version()` is the version the module was built as (the package's).

`@topolab/tda-wasm/ladder` has its own `load`, `unload`, `isLoaded` and
`version`, and reads `ladder.wasm` the same way
(`@topolab/tda-wasm/ladder.wasm`). `@topolab/tda-wasm/mapper` runs in the
root's module and re-exports the root's `load`. In a Web Worker, load once in the worker and
post results back: they are plain data (see [Data](#data)).

## Quick start

Save as `quickstart.mjs` in a project that has the package installed (or in
the root of a built checkout, where Node resolves the package's own name) and
run `node quickstart.mjs`.

```js
import { load, pointCloud, alphaComplex, persistence, alphaPersistence, bettiNumbers } from '@topolab/tda-wasm';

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

The comment after each `console.log` is the value it prints, written as
JavaScript (a typed array as an array, several arguments separated by
commas). `test/readme_examples.test.mjs` runs every `js` example of this
README as written and compares what it prints with those comments.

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
import { load, pointCloud, ripsPersistence } from '@topolab/tda-wasm';

await load();

const rows = [[0, 0], [1, 0], [0, 1], [1, 1]];
const a = pointCloud(rows);                                   // { coords: Float64Array(8), d: 2 }
const b = { coords: Float64Array.from(rows.flat()), d: 2 };   // the same cloud from a flat array
const n = rows.length;
const distances = new Float64Array(n * n);
for (let i = 0; i < n; i++) {
  for (let j = 0; j < n; j++) distances[i * n + j] = Math.hypot(rows[i][0] - rows[j][0], rows[i][1] - rows[j][1]);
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
to 16 axes. 0.2 took the extents fastest axis first (`[width, height]`):
reverse such a list.

> **A reversed shape on a non-square image runs and gives a wrong diagram.**
> It does not transpose the picture: it reads the flat array with the wrong
> stride. Only a square grid is safe from it, which is why such a mistake can
> pass tests on square images.

```js
import { load, cubicalPersistence } from '@topolab/tda-wasm';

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
before its cofaces. (Until 2026-10-13 there was one exception: where the
input's ties are not exact in double precision the full Čech complex could
carry a face one ulp above a coface; since then the builder raises such a
coface to its faces' values, see `cechComplex` below.) 0.2 listed each
simplex's vertices decreasing (the
order GUDHI's C++ simplex tree and Ripser's combinatorial numbering use) and
put the alpha and Delaunay–Čech complexes in a simplex tree's order; the set
of simplices and every value are unchanged.

Every function that takes simplices accepts each simplex's vertices in any
order and sorts them; a vertex listed twice in one simplex is a `RangeError`.
That holds for a complex (`persistence`, `volumeOptimalCycles`), for
`flatten`, which returns the lists sorted, and for the ladder filtrations
(`@topolab/tda-wasm/ladder`); zigzag operations name their faces by cell id,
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
complex. Some builders return extras beside the arrays: the k-fold cover
complex its `mosaicVertices` and `diagnostics`, the box filtration its grid
(`numSteps`, `stepSize`, `growth`, `maxBirthStep`, `numEdges`), `diagnostics`
and, on request, the grown `boxes`. A cubical complex is
`{ shape, cells, dims, filtrations, scale: 'value' }`, each cell by its
position in the bitmap of `2 · shape[i] + 1` positions along axis `i`, in the
order (value, cell dimension, bitmap position).

### Diagrams

A diagram is `{ pairs, scale, coeff }`. `pairs[k]` lists the classes of
`H_k` as `[birth, death, birth, death, …]` in a `Float64Array`, essential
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
holds bars about `1e-16` long: a cycle born at one rounding of a length and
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
import { load, pointCloud, ripsPersistence } from '@topolab/tda-wasm';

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
| `'edgeLength'` | an edge length, twice a ball radius | `ripsComplex`, `ripsPersistence`, `ellipsoidRipsComplex`, `ellipsoidRipsPersistence` | `maxEdgeLength` |
| `'radius'` | the radius of a ball | `cechComplex`, `cechPersistence`, `delaunayCechComplex`, `ellipsoidCechComplex`, `ellipsoidCechPersistence` | `maxRadius` |
| `'squaredRadius'` | a squared radius, negative at weighted vertices | `alphaComplex`, `alphaPersistence`, `coupledAlphaComplex`, `kFoldCoverComplex`, `kFoldCoverPersistence` | `maxSquaredRadius` |
| `'squaredRelaxation'` | the witness relaxation, a squared length | `witnessComplex` | `maxSquaredRelaxation` |
| `'epsilon'` | the wing length ε | `wingComplex`, `wingPersistence` | `maxEpsilon` |
| `'growthRadius'` | the ℓ∞ radius `j · stepSize` within which the boxes grow | `boxFiltration`, `boxFiltrationPersistence` | `stepSize`, `maxSteps` |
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

A bad argument throws a `TypeError` (a value of the wrong type) or a
`RangeError` (a value out of range), whose message names the parameter as the
API calls it (`points.coords`, `maxEdgeLength`, `coeff`, `opts`). An input an
engine refuses (a complex that is not closed, an operation that does not make
a zigzag, coincident points for the k-fold cover) is a `RangeError` with the
engine's own message. A size limit or a failure inside an engine is an
`Error` with the engine's message, and so is a call before `load()`. There are
no error classes or codes of the package's own.

```js
import { load, pointCloud, ripsPersistence, persistence, zigzagPersistence, insertOp } from '@topolab/tda-wasm';

await load();

const square = pointCloud([[0, 0], [1, 0], [0, 1], [1, 1]]);
const error = (f) => { try { f(); } catch (e) { return `${e.name}: ${e.message}`; } };

console.log(error(() => ripsPersistence({ coords: [0, 0, 1, 0], d: 2 }))); // 'TypeError: points must be a point cloud { coords: Float64Array, d: number }, got an object'
console.log(error(() => ripsPersistence(square, { maxEdgeLength: -1 }))); // 'RangeError: maxEdgeLength must be non-negative, got -1'
console.log(error(() => persistence({ vertices: [0, 1], offsets: [0, 2], filtrations: [0] }))); // 'RangeError: invalid input: the complex is not closed: simplex 0 [0, 1] has the vertex 0, which is not a simplex of the complex'
console.log(error(() => zigzagPersistence([insertOp(0, [], 0), insertOp(1, [0], 1)]))); // 'RangeError: zigzag: operation 1 inserts the edge 1 with 1 face; an edge has two vertices'
```

### Coefficient fields

`coeff` is the prime `p` of the coefficient field `Z/p`: any prime from 2 to
2147483647 (2^31 − 1), default 2; anything else is a `RangeError`
(`coeff must be a prime from 2 to 2147483647, got …`). The bound is where the
engines stay exact (`rust/tda-core/src/field.rs`, `src/check.ts`): a sum of
two elements stays below 2^32, a product is taken in 64 bits, an inverse comes
from a table below 2^16 and from Fermat's `a^(p − 2)` above, and 2^31 − 1, a
prime, is the largest integer a 32-bit `int` argument of the module carries. 0.2 stopped
at 46337, GUDHI's `Field_Zp` limit. Zigzag persistence is over Z/2 only; 2D
cubical diagrams and H0 and H2 of volumes are the same over every field.

The real projective plane is where the field shows: over Z/2 it has a loop and
a void, over any odd prime neither.

```js
import { load, flatten, persistence, bettiNumbers } from '@topolab/tda-wasm';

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

## Migrating from 0.2

[`docs/MIGRATION-0.3.md`](docs/MIGRATION-0.3.md) maps every 0.2 call, type and
option to its replacement; nothing of the 0.2 API is kept. In short:

- `new GudhiPersistentCohomology()` and `initialize()` become `await load()`
  and plain functions, imported from `@topolab/tda-wasm`.
- Flat coordinates with a `dimension` argument become a point cloud
  `{ coords, d }`; image extents fastest axis first become `shape` in NumPy's
  order (reversed).
- Pairs `[dimension, birth, death] * m` become a diagram whose `pairs[k]` holds
  the pairs of `H_k`.
- `computeXComplex` becomes `xComplex`, `computeXPipeline` becomes
  `xPersistence` (`complex: true` for the complex); the complex handles are
  gone.
- `coeffField`, `modulus` become `coeff`, any prime up to 2^31 − 1; each scale
  has one cutoff name; the ellipsoidal Čech complex is on the radius scale.
- The distances take one dimension's pairs and return the matching too; the
  greedy Wasserstein approximation is gone.
- `ValidationError` becomes `TypeError` or `RangeError`.

## Usage examples

Each `js` block below is a complete module: it imports what it uses and loads
the module itself.

### Rips complex and persistence

`ripsComplex` builds the complex GUDHI's `Rips_complex` builds (the same
simplices, every value bit) by clique enumeration in the Rust core, without a
simplex tree; `maxEdgeLength` is required, and complexes above 2^25 simplices
are refused with an `Error`. For the diagram alone, `ripsPersistence` skips the
complex: the Rust core computes the pairs of H0 to H`maxDim` with GUDHI's
values (see [Rust persistence core](#rust-persistence-core)).

```js
import { load, pointCloud, ripsComplex, ripsPersistence, persistence } from '@topolab/tda-wasm';

await load();

// Eight points on the unit circle.
const rows = [];
for (let i = 0; i < 8; i++) rows.push([Math.cos((2 * Math.PI * i) / 8), Math.sin((2 * Math.PI * i) / 8)]);
const points = pointCloud(rows);

// The diagram alone: H0 and H1 (maxDim defaults to 1); no complex is built.
const D = ripsPersistence(points);
console.log(D.pairs.map((p) => p.length / 2)); // [8, 1]
// The loop is born with the sides, 2 sin(π/8), and dies with the chords 2 sin(3π/8).
console.log(Array.from(D.pairs[1]));            // [0.7653668647301798, 1.8477590650225735]

// The complex itself, up to triangles, and its persistence.
const complex = ripsComplex(points, { maxEdgeLength: Infinity, maxSimplexDim: 2 });
console.log(complex.filtrations.length);       // 92
const E = persistence(complex);
console.log(Array.from(E.pairs[1]));           // [0.7653668647301798, 1.8477590650225735]
console.log(E.pairs[1].length / 2);            // 1
```

`ripsComplex` and `ripsPersistence` take a distance matrix
`{ distances }` in place of the points (see [Data](#point-clouds-and-distance-matrices)).

### Čech and Delaunay–Čech complexes

`cechComplex` is the full Čech complex: every vertex set whose smallest
enclosing ball has radius `<= maxRadius`, up to `maxSimplexDim`, valued by that
radius. It grows combinatorially: 1,994,733 simplices for 2,000 points on a
noisy torus at radius 0.15. For its **persistence** use `cechPersistence`: for
points in dimension 1 to 3 it computes on the Delaunay–Čech complex
(`delaunayCechComplex`), the faces of the Delaunay triangulation valued by the
same enclosing-ball radii, whose diagram is the Čech diagram (Bauer and
Edelsbrunner, Trans. AMS 2017). On that torus it has 41,718 simplices, and the
call took 29 ms instead of 4.9 s (measured 2026-10-04 with 0.2's
`computeCechPipeline`, the engine `cechPersistence` runs, against the full
Čech pipeline before it; `benchmarks/delaunay_cech/RESULTS.md`).

```js
import { load, pointCloud, cechComplex, cechPersistence, delaunayCechComplex, persistence } from '@topolab/tda-wasm';

await load();

const rows = [];
for (let i = 0; i < 8; i++) rows.push([Math.cos((2 * Math.PI * i) / 8), Math.sin((2 * Math.PI * i) / 8)]);
const points = pointCloud(rows);

const D = cechPersistence(points, { maxRadius: Infinity, maxSimplexDim: 2 });
console.log(D.scale);                           // 'radius'
console.log(Array.from(D.pairs[1]));            // [0.3826834323650899, 1]

const full = cechComplex(points, { maxRadius: Infinity, maxSimplexDim: 2 });
const dc = delaunayCechComplex(points, { maxRadius: Infinity });
console.log(full.filtrations.length, dc.filtrations.length); // 92, 27
console.log(Array.from(persistence(full).pairs[1])); // [0.3826834323650899, 1]
```

These points lie on one circle up to rounding: every triangle's exact radius
rounds to 1, and both complexes value those triangles at 1 (a value is within
2^-44 of its exact radius, and within an ulp of it in the common case;
[docs/NUMERICAL_CONTRACTS.md](docs/NUMERICAL_CONTRACTS.md), "Čech and
Delaunay–Čech filtration values"). On input in general position the two
diagrams agree bit for bit below `maxSimplexDim`; on input whose ties are not
exact in double precision (grids at 0.1 spacing, points on a circle) they
agree to within a few ulps ([WASM_HONESTY.md](WASM_HONESTY.md), row
"Delaunay–Čech").

In dimension `maxSimplexDim` itself a truncated full Čech complex has classes
only the truncation creates (cycles the missing simplices would fill);
`cechPersistence` does not report them, and reports nothing in dimensions at
or above the dimension of the points, where the Čech diagram is empty. With
`complex: true` it returns the Delaunay–Čech complex for points in dimension 1
to 3; for the full complex call `cechComplex`. Above dimension 3
`cechPersistence` computes on the full complex, whose values are monotone as
built (until 2026-10-13 it first lowered each face that rounding put one ulp
above a coface, because `persistence` refuses such a complex; the builder now
raises the coface instead, at most a few ulps). Repeated points keep their first copy. Degenerate input
(lattices, cospherical, collinear, coplanar and repeated points) is handled by
the triangulation's symbolic perturbation rather than a fallback; what that
guarantees is in [WASM_HONESTY.md](WASM_HONESTY.md), row "Delaunay–Čech".

### Alpha complex (weighted or unweighted)

`alphaComplex` takes points in 3D and, optionally, one weight per point (a
squared radius, finite and non-negative); a vertex enters at minus its weight.
`maxSquaredRadius` drops the simplices valued above it; the filtration is
monotone, so what is left is a closed complex.

```js
import { load, pointCloud, alphaComplex, alphaPersistence, bettiNumbers } from '@topolab/tda-wasm';

await load();

const points = pointCloud([[1, -1, -1], [-1, 1, -1], [-1, -1, 1], [1, 1, 1], [2, 2, 2]]);
const weights = [4, 4, 4, 4, 1];

const complex = alphaComplex(points, { weights });
console.log(complex.filtrations.length);        // 29
console.log(complex.filtrations[0]);            // -4

const D = alphaPersistence(points, { weights });
console.log(Array.from(bettiNumbers(D, -2)));   // [1, 3, 0, 0]
console.log(Array.from(D.pairs[2]));            // [-1.3333333333333333, -1]
```

Without a cutoff, near-degenerate input can end with very large values for
the last tetrahedra: genuine values, rarely wanted.

Every cloud is built at its exact affine rank, so a cloud that is flat only up
to rounding (points `o + s a + t b` with decimal `a`, `b`) is a 3D complex of
very thin tetrahedra. `flatTolerance` (on `alphaComplex`, `alphaPersistence`
and `delaunayCechComplex`; a finite number `>= 0`, default off) asks for the
projection instead: a cloud of full exact rank whose least-squares line
(tried first) or plane moves no point farther than `flatTolerance` times its
extent (the largest distance from the centroid) is projected onto it, and the
result carries `flattened: { rank, maxDistance }` (the dimension used and the
largest distance a point moved). The result is the exact complex of the
projected points (computed in double), not of the input; exactly flat input
is never changed. For unweighted input every radius-scale diagram is within
bottleneck distance `maxDistance` of the input's (alpha's squared radii: a
pair at radius r moves by at most `2 r maxDistance + maxDistance^2`); no such
bound is claimed for weighted input. `flatTolerance: 1e-11` reproduces the
flattening decisions of the versions before 2026-10-17, not their values.

### Ellipsoid complex (Rips-type)

The Rips-type ellipsoid complex of [arXiv:2408.11450](https://arxiv.org/abs/2408.11450) (Canova, Kališnik, Moser, Rieck, Žegarac). Each point gets an anisotropic ellipsoid oriented by a local PCA frame, an edge appears when two ellipsoids first touch, and higher simplices come from flag expansion.

This is a **flag complex**, which is what the paper builds and says it builds (Def. 2.2: "the Rips-type ellipsoid complex is a *flag complex*"). It is **not a nerve** and no nerve lemma applies to it. The paper's §2.1 considers the Čech-like nerve variant and rejects it as computationally too expensive; this package implements that variant separately as `ellipsoidCechComplex` below.

Values are **twice the birth radius**, on the Rips scale (`'edgeLength'`), so `axes: 1` (balls) reproduces `ripsComplex` exactly, and the cutoff is `maxEdgeLength`. This matches the reference implementation's own radius-to-Rips conversion.

```js
import { load, pointCloud, ellipsoidRipsComplex, ellipsoidRipsPersistence, ellipsoids } from '@topolab/tda-wasm';

await load();

// Twelve points on an ellipse with semi-axes 2 and 1.
const rows = [];
for (let i = 0; i < 12; i++) rows.push([2 * Math.cos((2 * Math.PI * i) / 12), Math.sin((2 * Math.PI * i) / 12)]);
const points = pointCloud(rows);
const opts = { neighbors: 4, axes: 2, maxSimplexDim: 2 };

console.log(ellipsoidRipsComplex(points, opts).filtrations.length); // 298
const D = ellipsoidRipsPersistence(points, opts);
console.log(Array.from(D.pairs[1]));            // [1.0488458657711395, 3.683663570172871]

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

Without `maxEdgeLength` every pair of ellipsoids eventually touches, so the
proximity graph is complete and flag expansion enumerates all C(n,3) triples,
as the Rips builder does for the same reason. A cutoff both keeps the graph
sparse and lets the pruning bound skip pairs before the solver runs. See
[benchmarks/RESULTS_ELLIPSOID.md](benchmarks/RESULTS_ELLIPSOID.md).
`ellipsoids` returns the fitted ellipsoids themselves, the same fit the
complex uses, so a drawing matches the complex.

### Ellipsoidal Čech complex (a true nerve)

The ellipsoidal Čech complex of [arXiv:2606.01548](https://arxiv.org/abs/2606.01548) (Giunti, Hill, Ye). The same ellipsoids as the Rips-type builder above (the same local-PCA fitting and options), but a simplex enters only when the ellipsoids of **all** its vertices share a common point, not when they merely touch pairwise.

This one **is a nerve**, and the argument is short enough to state rather than cite:

1. At every radius the sets are ellipsoids, hence convex.
2. An intersection of convex sets is convex, so every subfamily intersection is empty or contractible.
3. A cover whose finite intersections are all contractible is a *good cover*, and the nerve lemma applies to it.
4. The complex built here is by definition that nerve.
5. Growing the radius induces the inclusions of covers and hence of nerves, so the statement holds at every scale simultaneously.

So the persistence of this filtration is the persistence of the growing union of ellipsoids, a guarantee the flag complex does not have, because pairwise intersection does not imply a common point. (The source paper's Fig. 1 is exactly three ellipses that meet pairwise long before they meet as a triple.)

Values are **the radius** (scale `'radius'`, cutoff `maxRadius`), the scale of every Čech complex: half the value the Rips-type builder gives a simplex. (0.2 reported twice the radius here, with a cutoff `maxFiltration` on that scale.)

```js
import { load, pointCloud, ellipsoidCechComplex, ellipsoidCechPersistence, ellipsoidRipsPersistence } from '@topolab/tda-wasm';

await load();

const rows = [];
for (let i = 0; i < 12; i++) rows.push([2 * Math.cos((2 * Math.PI * i) / 12), Math.sin((2 * Math.PI * i) / 12)]);
const points = pointCloud(rows);
const opts = { neighbors: 4, axes: 2, maxSimplexDim: 2, maxRadius: 3 };

console.log(ellipsoidCechComplex(points, opts).filtrations.length); // 235

// The longest bar of one dimension's pairs.
const longest = (p) => {
  let best = 0;
  for (let i = 2; i < p.length; i += 2) if (p[i + 1] - p[i] > p[best + 1] - p[best]) best = i;
  return [p[best], p[best + 1]];
};
const nerve = ellipsoidCechPersistence(points, opts);
const flag = ellipsoidRipsPersistence(points, { neighbors: 4, axes: 2, maxSimplexDim: 2 });
console.log(longest(nerve.pairs[1]));           // [0.5244229328855697, 2.0972579239888924]
// The same loop in the flag complex, on the edge-length scale: born at twice the radius, dead at 3.68 (radius 1.84).
console.log(longest(flag.pairs[1]));            // [1.0488458657711395, 3.683663570172871]
console.log(nerve.pairs[1].length / 2, flag.pairs[1].length / 2); // 40, 1
```

Two things you can check, and which the test suite does:

- **`axes: 1` reproduces `cechComplex`.** With isotropic ellipsoids the minimal intersection radius of a family is the minimum enclosing ball radius of its centres, so the two builders agree simplex for simplex (measured to 1.8e-16 in 2D and 3.0e-16 in 3D).
- **The nerve is a subcomplex of the flag complex, never the reverse**, and each shared simplex is born no earlier in it, on a common scale. The 1-skeletons agree bit for bit: an edge's radius here is half its Rips-type value, because the minimal intersection radius of a pair is the pairwise touch radius.

What the difference buys is a property of the cloud, not a constant. On the `noisy_circle_2d` fixture (60 points, `neighbors: 8`, `axes: 2`) the H1 loop is born at the same scale in both (radius 0.139, edge length 0.278) and dies at radius 1.792 in the nerve against edge length 2.459 (radius 1.229) in the flag complex: a lifetime of 1.653 against 1.090 on the radius scale. Over all 34,220 triangles the nerve/flag birth ratio on a common scale has median 1.000000, p99 1.3428 and maximum 1.5219, so the max-of-edges shortcut is exact for the typical triple and badly optimistic for a fifth of them. On the `ellipse_2d` fixture the same comparison gains only 1.2%. Both are pinned in `test/canonical_datasets.test.mjs`.

The nerve's H1 also holds short bars, 39 in the example above (relative lengths 1e-8 to 4e-3): where three ellipses meet pairwise before all three share a point, the triangle enters after its edges, and the cycle of those edges lives in between; the flag complex, which adds the triangle with its last edge, has none. On other input such a bar can be a few ulps long, where a triangle's radius equals its edges' to within the solver's certified relative tolerance (1e-10). Birth times come from a solver with a **two-sided certificate**: any point bounds the radius above (it is a common point at that radius), and any weight vector in the probability simplex bounds it below through convex duality. Both bounds are valid at every iterate, so the enclosure is correct whatever the iteration does and the tolerance is a certified relative error. See `rust/tda-core/src/ellipsoid/cech.rs` (a port of the C++ `archive/cpp:test/native/ellipsoid_cech.hpp`, which derives it; on the branch `archive/cpp`) and the oracle rows in [WASM_HONESTY.md](WASM_HONESTY.md).

Cost: without `maxRadius` every family eventually shares a point, so the complex is the same *set* of simplices as the uncapped flag complex and every triple costs a solve rather than a max of three numbers (measured on 60 points with a full 2-skeleton: 94–115 ms against 40–46 ms). Pass a cutoff.

### Wing complex (2D, flag / Rips-type)

Written in this repository from Weng–Zhao, *Persistent homology via curvature-adaptive wing complexes*, AIMS Mathematics 11(1):785–809, 2026, doi:[10.3934/math.2026034](https://doi.org/10.3934/math.2026034); the authors' code is in an unreleased fork of a-zeg/ellipsoids (as of 2026-08-31), so there is no reference implementation to compare against. **2D only.** The complex is the **flag complex (Rips-type)** of pairwise wing intersection, not a nerve. Values on the wing scale ε (`'epsilon'`, cutoff `maxEpsilon`).

`normals` is either a neighbour count `k >= 2` (the builder estimates unit normals by an osculating-circle fit on the `k` nearest neighbours) or the unit normals themselves, `[x0, y0, x1, y1, …]`.

```js
import { load, pointCloud, wingComplex, wingPersistence, wings } from '@topolab/tda-wasm';

await load();

const rows = [];
for (let i = 0; i < 12; i++) rows.push([2 * Math.cos((2 * Math.PI * i) / 12), Math.sin((2 * Math.PI * i) / 12)]);
const points = pointCloud(rows);
const opts = { q: 1 / 3, theta: Math.PI / 2, normals: 6, maxSimplexDim: 2 };

const D = wingPersistence(points, opts);
console.log(Array.from(D.pairs[1]));            // [0.4978348882278572, 1.7709895316715234]

// The wings the complex was built from, for drawing: at scale eps, wing i is the hexagon point + eps · outline[v].
const w = wings(points, { q: 1 / 3, theta: Math.PI / 2, normals: 6 });
console.log(w[0].normalSource, w[0].point);     // 'osculating', [2, 0]

// Fed back as normals, the estimated normals reproduce the complex bit for bit.
const a = wingComplex(points, opts);
const b = wingComplex(points, { ...opts, normals: w.flatMap((x) => x.normal) });
console.log(a.filtrations.every((f, i) => Object.is(f, b.filtrations[i])) && a.vertices.every((v, i) => v === b.vertices[i])); // true
```

This matters more here than it does for the ellipsoids. With a neighbour count the builder *estimates* the normals, and a wing is defined by its normal: re-estimating them in a renderer produces a different wing than the one whose birth is on the barcode. So `wings` returns the builder's own: feeding `w.flatMap((x) => x.normal)` back in as `normals` reproduces the complex **bit for bit**, which `test/wing.test.mjs` pins on `noisy_circle_2d`, `ellipse_2d`, `dogbone_2d` and a unit circle across 24 (cloud, k, q, θ) combinations.

The k nearest neighbours of a point are the k smallest (squared distance, index) pairs: among neighbours at the same distance the lower indices win (since 2026-10-15; before, the C++ library's partition chose). `normalSource` says where each normal came from: `'supplied'`, `'osculating'` (the circle fit), `'tangent'` (the fit was singular or its radius exceeded 1e6 times the local kNN scale, so the PCA tangent took over) or `'isolated'`. `curvatureRadius / neighborhoodScale` is the ratio that clamp tests, so you can see how close a point came to the fallback. Estimated normals carry the failure modes the source paper does not address, because it uses exact second-derivative normals: at an inflection the osculating centre jumps sides and the normal flips, noise can reverse a wing outright, and `k` has to sit between the noise scale and the feature scale. A wing drawn from an estimated normal is exactly as trustworthy as the birth that normal produced.

### k-fold cover complex (multicover, fixed k)

**Guarantee: exact (order-k Delaunay nerve).** The sublevel sets of this
filtration are homotopy equivalent to the k-fold cover
`Cover_k(X, r) = {x : |B(x, r) ∩ X| ≥ k}` at every radius, and the equivalence
commutes with the inclusions: the "Almost Nerve" lemma of Edelsbrunner and
Osang, *The Multi-cover Persistence of Euclidean Balls*, SoCG 2018 (LIPIcs
99:34; journal version Discrete Comput. Geom. 65 (2021) 1296–1313). So the
persistence of this filtration **is** multicover persistence; it is not an
approximation and carries no `(1+ε)` tag. `k = 1` is the ordinary alpha
complex.

The naive "k-wise Čech complex" is *not* a model for `Cover_k`: k-wise ball
intersections need not be contractible, so their nerve is not a nerve. The
correct model is the order-k Delaunay mosaic, built level by level from a
single order-1 weighted Delaunay triangulation per level (Edelsbrunner and
Osang, *A Simple Algorithm for Higher-order Delaunay Mosaics and Alpha
Shapes*, arXiv:2011.03617, Algorithm 1) over the package's exact 3D regular
triangulation (Rust): no CGAL, no 4-dimensional triangulation. Translations
preserve every input bit. Level sites use exact subset sums and exact lifted
heights; expansion predicates decide signs that the floating-point filters
cannot certify (2026-10-17, fixes #77). Filtration values retain the 2^-44
relative accuracy contract in [NUMERICAL_CONTRACTS](docs/NUMERICAL_CONTRACTS.md).

Vertex ids in the result index into `mosaicVertices`, **not** into the
points: a vertex of the order-k mosaic stands for a k-subset of the input (the
k points nearest to its order-k Voronoi domain).

```js
import { load, pointCloud, kFoldCoverComplex, kFoldCoverPersistence } from '@topolab/tda-wasm';

await load();

// 30 points in the unit cube from a fixed generator (Park–Miller), so the output is reproducible.
let seed = 1;
const random = () => (seed = (seed * 48271) % 2147483647) / 2147483647;
const points = pointCloud(Array.from({ length: 30 }, () => [random(), random(), random()]));

const cover = kFoldCoverComplex(points, { k: 2 });
console.log(cover.mosaicVertices.length);         // 158
// Vertex 0 stands for input points 0 and 3.
console.log(cover.mosaicVertices[0]);             // [0, 3]
console.log(cover.filtrations.length);            // 3439
console.log(cover.diagnostics.intervalAnomalies); // 0

const D = kFoldCoverPersistence(points, { k: 2, coeff: 3 });
console.log(D.pairs.map((p) => p.length / 2));    // [65, 98, 38, 0]
```

Limits worth knowing:

- **Unweighted points only.** The level-by-level construction rests on Theorem 5
  of arXiv:2011.03617, which does not hold for weighted points.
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
- `diagnostics.clampedCells` counts mosaic **cells** with non-finite radii
  from overflow or dependent support, over all radii. Finite radii are retained.
  `diagnostics.squaredRadiusBound` is the historical clipping threshold,
  retained as an informational diagnostic. `diagnostics.intervalAnomalies`
  must be 0.

### Box filtration (2D/3D, a nerve)

Written in this repository from the definitions of Alvarado, Gupta and
Krishnamoorthy, *Box Filtration*, [arXiv:2404.05859](https://arxiv.org/abs/2404.05859).
The repository the paper names (github.com/pragup/Box-Filteration) returned
404 when checked on 2026-09-01, so there is no reference implementation to
compare against.

Each point starts as a degenerate box and grows, one step of `stepSize` (π in
the paper) at a time, inside the ℓ∞ ball of radius `j · stepSize` around
itself. Growth is worth taking when it covers other points, each worth
`growth` (the paper's α), for less than it costs in added width, each unit of
which costs `1 − growth`. Because the boxes grow asymmetrically and at
different rates per axis, the cover adapts to how the points are laid out.

**Guarantee: this one is a nerve.** Axis-aligned boxes have the Helly property
axis by axis, so a family of boxes that intersects pairwise already shares a
common point (the paper's Lemma 2.24). The flag complex of the box-intersection
graph therefore *is* the nerve of the cover, and the nerve lemma applies in
full. That is the opposite of the situation for the wing and ellipsoid
complexes above, which are flag complexes with no nerve claim available.

```js
import { load, pointCloud, boxFiltration, boxFiltrationPersistence } from '@topolab/tda-wasm';

await load();

const rows = [];
for (let i = 0; i < 12; i++) rows.push([Math.cos((2 * Math.PI * i) / 12), Math.sin((2 * Math.PI * i) / 12)]);
const points = pointCloud(rows);
const opts = { stepSize: 0.1, growth: 0.5, maxSimplexDim: 2 };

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
  `dogbone_2d` fixture at `growth` 0.5, a step of 0.3 loses the neck-corridor
  loop entirely, 0.1 shows all three features at 2, 2 and 1 steps, and 0.05
  shows them at 4, 4 and 2.
- Diagrams computed at different step sizes are not comparable bar for bar; a
  bottleneck distance between them largely measures the difference in grids.

Other limits worth knowing:

- **2D and 3D only**, point cover only. The paper's pixel cover, box mapper and
  k-optimal expansion are not implemented.
- **Duplicate points are accepted** and connect at value 0, as do collinear
  clouds and a single point. This differs from the k-fold cover, which refuses
  duplicates because they break the order-k mosaic; here a duplicate is just
  two cover elements that always coincide.
- **Reproducible bit for bit** on all input, degenerate included. The step
  index is an integer, box corners come from closed-form interval arithmetic,
  and the intersection tests are exact interval comparisons with no epsilon.
- **`growth` is the knob that matters.** At 0 boxes never grow and the complex
  stays discrete; at 1 every box fills its whole neighbourhood, which makes the
  result the ℓ∞ Rips filtration sampled on the grid. Values around 0.5 are
  what the paper's experiments use.
- **Uncapped runs end in a complete complex**, because the paper's `m` is the
  first step whose neighbourhood covers the whole cloud. Use `maxSteps` to stop
  earlier; `maxBirthStep` reports the last step at which an edge was born.
- **No LP solver ships.** The paper solves a linear program per box per step.
  That program does not separate per coordinate (a counterexample is pinned in
  the native suite), but its objective is L♮-convex, so exact steepest descent
  with a closed-form line search finds the global optimum, and an exact
  zero-cost widening pass replaces the paper's binary search for the largest
  optimal box. `diagnostics.iterationCapHits` must be 0.
- `boxes: true` returns `boxes[step][i] = { lower, upper }` for renderers that
  want to draw the cover growing. It is opt-in because it costs
  `(numSteps + 1) · n` box records.

### Euclidean witness complex

*Weak* (relaxed) witness complex only, written from the definitions (de Silva and Carlsson 2004, relaxed as in Boissonnat, Guibas and Oudot 2009; they are stated at the top of `rust/tda-core/src/geometry/witness.rs`): the semantics of GUDHI's `Euclidean_witness_complex`, the same complex wherever the landmarks agree; the strong witness complex is not implemented. Landmarks are chosen from the input points by deterministic farthest-point sampling (the greedy permutation, fixed starting index 0, an exact tie to the smallest index), not at random, so the same input always gives the same landmarks. The sampler is an edited port of GUDHI's `choose_n_farthest_points`, which breaks exact ties by its own slot order, as this package did until 2026-10-05, so grids and repeated points can get other landmarks than they did then. Vertex ids in the result index the landmarks in selection order, not the input points. Values are squared relaxations (`'squaredRelaxation'`, cutoff `maxSquaredRelaxation`).

```js
import { load, pointCloud, witnessComplex, persistence } from '@topolab/tda-wasm';

await load();

// 40 witnesses on the unit circle, 10 of them chosen as landmarks.
const rows = [];
for (let i = 0; i < 40; i++) rows.push([Math.cos((2 * Math.PI * i) / 40), Math.sin((2 * Math.PI * i) / 40)]);
const complex = witnessComplex(pointCloud(rows), { landmarks: 10, maxSquaredRelaxation: 2, maxSimplexDim: 2 });
console.log(complex.filtrations.length);        // 141
console.log(Array.from(persistence(complex).pairs[1])); // [0, 1.9309029188303568]
```

Nearest landmarks come from the kd-tree in `rust/tda-core/src/geometry/kdtree.rs` (2D and 3D,
more than 64 landmarks) or a scan of all landmarks (otherwise), computed only
as far as the enumeration reads them.

### Coupled alpha complex (2D)

`coupledAlphaComplex(points, { colors, maxSquaredRadius, maxSimplexDim })`: the
nerve of the sets `B(p, r) ∩ Vor(p, points of p's colour)` for a planar cloud
whose points are coloured 0 (survivors) or 1 (deleted). The simplices whose
vertices all have colour 0 form the survivors' own alpha complex, and the
whole complex has the homotopy type of the union of all the balls, so the two
rows of a commutative ladder come from one call (see
[`docs/COUPLED_ALPHA_2D.md`](docs/COUPLED_ALPHA_2D.md)). At most 24 points.
There is no `coupledAlphaPersistence`: the whole complex has the diagram of
the alpha complex of all the points, and its use is the inclusion of the
survivors' subcomplex.

```js
import { load, pointCloud, coupledAlphaComplex, materialize, flatten, persistence } from '@topolab/tda-wasm';

await load();

const colors = [0, 0, 0, 0, 1];
const points = pointCloud([[1, 0], [0, 1], [-1, 0], [0, -1], [0, 0]]);
const upper = coupledAlphaComplex(points, { colors, maxSimplexDim: 2 });
const lower = materialize(upper).filter((s) => s.vertices.every((v) => colors[v] === 0));
console.log(upper.filtrations.length, lower.length);  // 25, 14

// Over Z/2 the survivors' H1 is [0.5, 1); the whole complex has no H1.
console.log(Array.from(persistence(flatten(lower, 'squaredRadius')).pairs[1])); // [0.5, 1]
console.log(Array.from(persistence(upper).pairs[1]));  // []
```

### Fused build and persistence

`cechPersistence`, `alphaPersistence`, `kFoldCoverPersistence`,
`ellipsoidRipsPersistence`, `ellipsoidCechPersistence`, `wingPersistence` and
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
import { load, pointCloud, boxFiltration, boxFiltrationPersistence, persistence } from '@topolab/tda-wasm';

await load();

const rows = [];
for (let i = 0; i < 12; i++) rows.push([Math.cos((2 * Math.PI * i) / 12), Math.sin((2 * Math.PI * i) / 12)]);
const points = pointCloud(rows);
const opts = { stepSize: 0.1, growth: 0.5, maxSimplexDim: 2 };

const D = boxFiltrationPersistence(points, { ...opts, complex: true });
console.log(D.complex.numSteps, D.complex.filtrations.length);      // 19, 298
console.log(Object.keys(boxFiltrationPersistence(points, opts)));    // ['pairs', 'scale', 'coeff']

const E = persistence(boxFiltration(points, opts));
console.log(D.pairs.every((p, k) => p.length === E.pairs[k].length && p.every((x, i) => x === E.pairs[k][i]))); // true
```

### Betti numbers and curves

`bettiNumbers(diagram, t)` and `bettiCurve(diagram, grid)` read a diagram:
entry `k` counts the pairs of `H_k` with `birth <= t < death` (an essential
class at every `t >= birth`, `Infinity` included), the rank of `H_k` of the
complex of the simplices valued `<= t`. One entry or curve per
dimension of the diagram; the grid may be in any order. They run in the
Rust core (so `load()` first, as for every other function of a diagram); the
cost is one persistence computation plus O((pairs + grid) log pairs).

```js
import { load, pointCloud, ripsPersistence, bettiNumbers, bettiCurve } from '@topolab/tda-wasm';

await load();

const rows = [];
for (let i = 0; i < 8; i++) rows.push([Math.cos((2 * Math.PI * i) / 8), Math.sin((2 * Math.PI * i) / 8)]);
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
`@topolab/ot-wasm`, with its signatures, checks and messages.

```js
import { load, diagramBottleneck, diagramWasserstein } from '@topolab/tda-wasm';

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
`diagramBottleneck(A.pairs[1], B.pairs[1])`. 0.2's distances matched every
dimension together; per-dimension calls are what 0.2's `…ForDimension`
methods computed.

### Persistence landscapes

`persistenceLandscape(pairs, { grid, layers })` returns `layers` arrays,
`landscape[k − 1][i] = λ_k(grid[i])`: λ_k(t) is the k-th largest of
`max(0, min(t − birth, death − t))` over the finite pairs. Essential pairs
carry no tent.

```js
import { load, persistenceLandscape } from '@topolab/tda-wasm';

await load();

// Two nested pairs, (0, 4) and (1, 3).
const [first, second] = persistenceLandscape([0, 4, 1, 3], { grid: [0, 1, 2, 3, 4], layers: 2 });
console.log(Array.from(first));                 // [0, 1, 2, 1, 0]
console.log(Array.from(second));                // [0, 0, 1, 0, 0]
```

### Persistence images

`persistenceImage(pairs, { resolution, bounds, sigma, weightPower })` (Adams
et al., JMLR 18, 2017): each finite pair with `death > birth` adds
`persistence^weightPower` times a Gaussian of standard deviation `sigma`
(default 0.1) centred at `(birth, persistence)`, evaluated at the pixel
centres. `resolution` is `n` for `n × n` or `[rows, columns]`, NumPy's order:
rows along persistence (row 0 the lowest), columns along birth. `bounds`
defaults to `'auto'`: the finite pairs' births and persistences padded by
10 %, persistence from 0. The result is `{ values, shape, bounds }`, `values`
row-major, the shape of an image (`cubicalPersistence` takes it).

```js
import { load, persistenceImage } from '@topolab/tda-wasm';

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
import { load, cubicalComplex, cubicalPersistence, bettiCurve } from '@topolab/tda-wasm';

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
// Classes alive at each grey level (intervals are [birth, death)).
console.log(bettiCurve(D, [0, 50, 100]).map((c) => Array.from(c))); // [[1, 1, 1], [1, 1, 0], [0, 0, 0]]

// 3D (a volume, 3 × 3 × 3): a shell at 0 around a voxel at 7.
const shell = new Float64Array(27);
shell[13] = 7;
console.log(Array.from(cubicalPersistence({ values: shell, shape: [3, 3, 3] }).pairs[2])); // [0, 7]
```

For a 2D **vertex lower-star filtration (V-filtration)**, pass
`construction: 'V'`: each value belongs to a grid vertex, and every edge and
square enters at the largest value of its vertices. The implementation is the
Rust core's primal/planar-dual union-find over F₂ (Le Breton,
arXiv:2606.04801, §§3.1 and 4.1). It returns the positive-length H₀ and H₁
intervals and the essential H₀ interval. The two constructions differ where
pixels touch only at a corner:

```js
import { load, cubicalPersistence } from '@topolab/tda-wasm';

await load();

// Two pixels at 0 on a diagonal.
const image = { values: Float64Array.of(0, 9, 9, 0), shape: [2, 2] };
// T: the two closed pixels share a corner, one component from 0.
console.log(Array.from(cubicalPersistence(image).pairs[0]));                      // [0, Infinity]
// V: the two vertices at 0 are joined only by edges at 9.
console.log(Array.from(cubicalPersistence(image, { construction: 'V' }).pairs[0])); // [0, 9, 0, Infinity]
```

This implementation follows the primal/dual union-find construction in Le
Breton, *Fast Cubical Persistent Homology on 2D and 3D Images via Union-Find,
Pruning, and Lookup Tables* ([arXiv:2606.04801](https://arxiv.org/abs/2606.04801)).
It does not copy the authors' source code or generated lookup-table
artifacts. The V-construction covers 2D images only (another shape is a
`RangeError`); it does not implement the paper's 3D algorithm or its
lookup-table optimizations.

### Zigzag persistence

Zigzag persistence allows insertions and removals of cells. `insertOp(cell,
boundary, dim, value?)` and `removeOp(cell, value?)` make the operations
(`{ type: 'insert' | 'remove', cell, boundary, dim, value }`), and
`zigzagPersistence(ops)` returns `indexPairs[k]`, the bars of `H_k` on
operation indices (a class exists after operation `birth` and no longer after
operation `death`, `Infinity` when it is alive after the last operation), and,
when every operation has a value, `pairs[k]`, the same bars on those values.
The values must be monotone; giving some operations a value and others none is
a `RangeError`. `zigzagPersistence(ops, { minPersistence })` leaves out the
finite bars no longer than `minPersistence`, measured on the values in
`pairs` (with values `indexPairs` keeps every bar) and in operations in
`indexPairs` without values. The JSON ground-truth fixture (`test/ground_truth.json` →
`zigzag_persistence`) is **insert-only**; insertions and removals are covered
by GUDHI's C++ documentation examples (`test/zigzag_ground_truth.test.mjs`), 24
Dionysus 2 sequences (`test/python_zigzag.test.mjs`) and the barcodes the GUDHI
engine gave before it was removed (`test/no_gudhi.test.mjs`).

```js
import { load, insertOp, removeOp, zigzagPersistence } from '@topolab/tda-wasm';

await load();

const ops = [
  insertOp(0, [], 0, 0.0),      // vertex 0 at 0.0
  insertOp(1, [], 0, 0.1),      // vertex 1 at 0.1
  insertOp(2, [0, 1], 1, 0.2),  // the edge {0, 1} at 0.2
  removeOp(2, 0.5)              // the edge goes at 0.5
];

const z = zigzagPersistence(ops);
// Vertex 1's component dies when the edge joins it (operation 2) and is born again when the edge goes (operation 3).
console.log(Array.from(z.indexPairs[0]));       // [1, 2, 0, Infinity, 3, Infinity]
console.log(Array.from(z.pairs[0]));            // [0.1, 0.2, 0, Infinity, 0.5, Infinity]
console.log(z.scale, z.coeff);                  // 'value', 2
```

One engine: the FastZigzag conversion (Dey and Hou, ESA 2022,
arXiv:2204.11080) turns the zigzag into one ordinary filtration of a cone,
reduced over Z/2 by persistent cohomology. Z/2 only, no representative
cycles. Measurements: `docs/ZIGZAG_BACKEND.md`.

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
import { load, pointCloud, ripsPersistence, materialize } from '@topolab/tda-wasm';

await load();

// Eight points on the unit circle.
const rows = [];
for (let i = 0; i < 8; i++) rows.push([Math.cos((2 * Math.PI * i) / 8), Math.sin((2 * Math.PI * i) / 8)]);
const points = pointCloud(rows);

const result = ripsPersistence(points, { representatives: { dims: [1] } });
// The representatives are typed arrays; materialize() builds the objects.
const [loop] = materialize(result.representatives);
console.log(loop.dim, loop.pairIndex);          // 1, 0
// 2 sin(π/8), the side, and 2 sin(3π/8): the pair result.pairs[1][0], result.pairs[1][1].
console.log(loop.birth, loop.death);            // 0.7653668647301798, 1.8477590650225735
console.log(loop.simplices);                    // [[0, 1], [1, 2], [3, 4], [5, 6], [4, 5], [6, 7], [2, 3], [0, 7]]
console.log(loop.vertices);                     // [0, 1, 2, 3, 4, 5, 6, 7]

const cocycles = ripsPersistence(points, { representatives: { kind: 'cocycles', dims: [1] } });
console.log(materialize(cocycles.representatives)[0].simplices); // [[0, 7], [0, 6], [1, 7]]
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

Inverse persistent homology: given a finite pair, return the cycle that bounds
the smallest volume, and that volume as a list of top-dimensional simplices.
`volumeOptimalCycles(complex, { dim })` answers for every finite pair of
`H_dim`, `volumeOptimalCycles(complex, { dim, pair: [birth, death] })` for one.

```js
import { load, flatten, materialize, volumeOptimalCycles } from '@topolab/tda-wasm';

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
import { load, pointCloud, alphaComplex, volumeOptimalCycles, materialize } from '@topolab/tda-wasm';

await load();

// A regular tetrahedron: its four faces close a cavity at squared radius 8/3, the solid fills it at 3.
const points = pointCloud([[1, 1, 1], [1, -1, -1], [-1, 1, -1], [-1, -1, 1]]);
const cycles = volumeOptimalCycles(alphaComplex(points), { dim: 2 });
console.log(Array.from(cycles.births), Array.from(cycles.deaths)); // [2.6666666666666665], [3]
// One row of dim + 2 = 4 vertex ids per volume simplex.
console.log(Array.from(cycles.volumeVertices)); // [0, 1, 2, 3]
console.log(materialize(cycles)[0].volumeSimplices); // [[0, 1, 2, 3]]
```

### Commutative ladders (`@topolab/tda-wasm/ladder`)

A ladder filtration gives each simplex the column (1..n) at which it enters
the lower row and the column at which it enters the upper row of CL(n) (0 for
never). `decomposeCL4` gives the exact indecomposable decomposition of `H_q`
for n ≤ 4; `intervalApproximation` and `connectedPersistenceDiagram` give the
source-sink interval approximation and the connected persistence diagram for
any n. `ripsThinningLadder` builds the ladder of a point cloud and a thinned
copy of it with Rips complexes at given edge lengths. The options are
`{ dim, coeff }`. The engine is its own WebAssembly module with its own
`load()`; see [`docs/LADDER.md`](docs/LADDER.md).

```js
import { pointCloud } from '@topolab/tda-wasm';
import { load, ripsThinningLadder, decomposeCL4, intervalApproximation, connectedPersistenceDiagram, intervalName } from '@topolab/tda-wasm/ladder';

await load();

// Upper row: the octagon; lower row: every other point of it (a square). Rips at four edge lengths.
const rows = [];
for (let i = 0; i < 8; i++) rows.push([Math.cos((2 * Math.PI * i) / 8), Math.sin((2 * Math.PI * i) / 8)]);
const ladder = ripsThinningLadder(pointCloud(rows), { keep: rows.map((_, i) => i % 2 === 0), edgeLengths: [0.8, 1.5, 1.9, 2.1] });
console.log(ladder.n, ladder.lower.length);     // 4, 92

// The octagon's loop lives at columns 1 to 2, the square's at 2 to 3, and the inclusion maps one onto the other at column 2.
const d = decomposeCL4(ladder, { dim: 1 });
console.log(d.summands.map((s) => `${s.name} × ${s.multiplicity}`)); // ['[1,2]_2 ⊔ [2,3]_1 × 1']
console.log(d.isIntervalDecomposable);          // true

const a = intervalApproximation(ladder, { dim: 1 });
console.log(a.intervals.filter((iv, i) => a.delta[i] !== 0).map(intervalName)); // ['[1,2]_2 ⊔ [2,3]_1']
const record = connectedPersistenceDiagram(a, { title: 'Octagon and its square', provenance: 'the README example' });
console.log(record.schema, record.couplings.length); // 'topoLab.cpd.v1', 1
```

### Mapper (`@topolab/tda-wasm/mapper`)

`mapper(points, options)` returns the Mapper graph of a point cloud
(Singh–Mémoli–Carlsson 2007) as a `topolab.mapper.v1` record: the nerve
(1-skeleton) of the clustered pull-back of a one-dimensional interval cover of
a scalar lens. The graph is computed by the Rust core in the package's module
(since 2026-10-15; it was TypeScript with nothing to load before), so
`await load()` first: `load` is exported from `./mapper` too. It is not
persistent homology: another lens, cover or clusterer is another picture. See
[`docs/MAPPER_RECORD.md`](docs/MAPPER_RECORD.md) and
[`docs/MAPPER_INSTRUMENT.md`](docs/MAPPER_INSTRUMENT.md).

```js
import { pointCloud } from '@topolab/tda-wasm';
import { load, mapper } from '@topolab/tda-wasm/mapper';

await load();
// 24 points on the unit circle, the x coordinate as the lens.
const rows = [];
for (let i = 0; i < 24; i++) rows.push([Math.cos((2 * Math.PI * i) / 24), Math.sin((2 * Math.PI * i) / 24)]);
const record = mapper(pointCloud(rows), {
  filter: { method: 'coordinate', axis: 0 },
  cover: { intervals: 4, overlap: 0.3 },
  cluster: { method: 'threshold_components', epsilon: 0.3 }
});
console.log(record.schema);                     // 'topolab.mapper.v1'
// A cycle of six nodes: the circle's loop.
console.log(record.nerve.nodeCount, record.nerve.edgeCount); // 6, 6
console.log(record.nodes.map((n) => n.size));   // [9, 3, 3, 3, 3, 9]
```

### Prepared complexes (`@topolab/tda-wasm/experimental`, experimental)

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
  does not revive them. A handle that is never disposed lives until
  `unload()`, so dispose each one.
- Disposal frees the native allocations; the wasm memory's high-water mark
  stays until the module is unloaded.

Preparing and disposing cost a little less than one ordinary call, so a
handle pays from the second query on the same complex. On one quiet Apple M2
Ultra (Node 24.4.0, 11 alternating rounds, 2026-10-14), on a 219-cell and a
59,660-cell complex: preparation and disposal 24.9 us and 7.22 ms, a
`persistence` call 32.4 us and 9.36 ms, a reused query 8.5 us and 2.17 ms;
two queries with preparation and disposal were 1.5x and 1.6x faster than two
`persistence` calls, five 2.4x and 2.6x. Method and raw
numbers: [`docs/PREPARED-COMPLEX-INVESTIGATION.md`](docs/PREPARED-COMPLEX-INVESTIGATION.md),
`benchmarks/prepared.mjs`.

```js
import { load, flatten } from '@topolab/tda-wasm';
import { prepareComplex } from '@topolab/tda-wasm/experimental';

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
(`rust/tda-core`); the diagram distances run `rust/ot-diagram`, ot-wasm's
code. Both are linked into
the same WebAssembly module as everything else (`rust/tda-wasm`), so there
is nothing extra to load and no second wasm memory.

```js
import { load, pointCloud, ripsPersistence, cubicalPersistence } from '@topolab/tda-wasm';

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
cocycles are refused (an `Error`) and cycles are computed on the collapsed
filtration instead.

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
ripser.py / CubicalRipser fixtures. Timings against GUDHI, ripser.py and
CubicalRipser on the same inputs:
[`benchmarks/rust_core/RESULTS.md`](benchmarks/rust_core/RESULTS.md).

See [numerical contracts and fresh oracle checks](docs/NUMERICAL_CONTRACTS.md)
for exact simplex pairing, distance units and tolerances, experimental scopes,
convergence evidence, and commands that regenerate references in temporary
directories.

## API Reference

Generated from the JSDoc of `src/index.ts`, `src/ladder.ts`,
`src/mapper/index.ts` and `src/experimental.ts` by `npm run docs:api`: edit the JSDoc, not this
section. `npm run docs:api:check` fails when the two disagree, and so does
`test/api_reference.test.mjs`. `npm run docs` builds the TypeDoc pages into
`docs/api/` (not committed).

<!-- BEGIN GENERATED API REFERENCE -->

<!-- Generated by scripts/gen-api-reference.mjs from src/index.ts, src/ladder.ts,
     src/mapper/index.ts and src/experimental.ts. Do not edit by hand: run `npm run docs:api`. -->

### `@topolab/tda-wasm`

| Export | Kind | What it is |
|---|---|---|
| `alphaComplex` | function | The (weighted) alpha complex of points in three dimensions, over their exact regular triangulation: values are squared radii (scale `'squaredRadius'`), a vertex at minus its weight. |
| `AlphaComplexOptions` | interface | Options of `alphaComplex`. |
| `alphaPersistence` | function | The persistence of `alphaComplex`, built and reduced in one call: homology up to dimension 3. |
| `AlphaPersistence` | interface | The result of `alphaPersistence`. |
| `AlphaPersistenceOptions` | interface | Options of `alphaPersistence`. |
| `bettiCurve` | function | The Betti curves on `grid` (any order, no NaN): `curves[k][i]` is `bettiNumbers(diagram, grid[i])[k]`. |
| `bettiNumbers` | function | The Betti numbers at `t`, read off the diagram: entry `k` is the number of pairs of `H_k` with `birth <= t < death`, an essential class (death `Infinity`) counted at every `t >= birth`, `t = Infinity` included: the rank of `H_k` of the complex of the simplices valued `<= t`. |
| `BoxExtent` | interface | A box: its lower and its upper corner. |
| `boxFiltration` | function | The box filtration of points in two or three dimensions, a nerve (Alvarado, Gupta and Krishnamoorthy, arXiv:2404.05859): every point starts as a degenerate box and grows, a step at a time, inside the ℓ∞ ball of radius `j · stepSize` around itself (scale `'growthRadius'`), following the paper's rule: growth is worth taking when it covers other points (each worth `growth`) for less than it costs in added width (each unit worth `1 − growth`). |
| `BoxFiltration` | interface | The box filtration: the complex (vertex `i` is the box grown from point `i`; values exactly the grid `{0, stepSize, …, numSteps · stepSize}`), the grid, the diagnostics and, on request, the grown boxes. |
| `BoxFiltrationDiagnostics` | interface | Numerical diagnostics of the box filtration's growth engine. |
| `BoxFiltrationOptions` | interface | Options of `boxFiltration`. |
| `boxFiltrationPersistence` | function | The persistence of `boxFiltration`, built and reduced in one call: homology up to `maxSimplexDim`. |
| `BoxFiltrationPersistenceOptions` | interface | Options of `boxFiltrationPersistence`. |
| `BuilderPersistence` | interface | The result of a builder's `…Persistence` function: the diagram, and with `complex: true` the complex it was computed from. |
| `BuilderPersistenceOptions` | interface | Options every builder's `…Persistence` function takes beside the builder's own. |
| `CapacityDetails` | interface | Numbers describe a failed buffer request and committed wasm memory. |
| `CapacityError` | interface | A WebAssembly memory refusal; the next call needs no load(). |
| `cechComplex` | function | The Čech complex of a point cloud (at least 2 points): every vertex set whose smallest enclosing ball has radius `<= maxRadius`, up to `maxSimplexDim`, valued by that radius (exact geometry; scale `'radius'`). |
| `CechComplexOptions` | interface | Options of `cechComplex`. |
| `cechPersistence` | function | The persistence of the Čech complex of a point cloud (`cechComplex`), built and reduced in one call. |
| `CechPersistenceOptions` | interface | Options of `cechPersistence`. |
| `Complex` | interface | A filtered simplicial complex as three typed arrays (CSR): simplex `i` is `vertices[offsets[i] .. offsets[i + 1])`, its vertex ids in increasing order, entered at `filtrations[i]`. |
| `ComplexLike` | interface | What the functions that take a complex accept: a `Complex`, or the same three arrays as number arrays (converted, with integer checks), with or without `scale`. |
| `coupledAlphaComplex` | function | The coupled alpha complex of a planar two-colour point cloud: the nerve of the sets `B(p, r) ∩ Vor(p, points of p's colour)` (closed balls cut by each colour's own Voronoi cells; Reani and Bobrowski, "A Coupled Alpha Complex", Definition 3.1). |
| `CoupledAlphaComplexOptions` | interface | Options of `coupledAlphaComplex`. |
| `cubicalComplex` | function | Every cell of the cubical complex of an image or a volume, T-construction (each value on a top-dimensional cell, every lower cell at the smallest value of the top cells containing it), by the Rust core: the cells, values and order of GUDHI's `Bitmap_cubical_complex`. |
| `CubicalComplex` | interface | Every cell of a T-construction cubical complex, in the order (value, then cell dimension, then bitmap position). |
| `cubicalPersistence` | function | The sublevel-set persistence diagram of an image or a volume, homology up to the number of axes. 2-D and 3-D grids run the Rust core (union-find with Alexander duality; H1 of volumes by a cohomology reduction over `Z/coeff`); other grids (up to 16 axes) run the Rust core's reducer (rust/tda-core/src/persistence) over its cells. |
| `CubicalPersistenceOptions` | interface | Options of `cubicalPersistence`. |
| `delaunayCechComplex` | function | The Delaunay–Čech complex of points in dimension 1, 2 or 3: every face of the Delaunay triangulation, valued by the radius of the smallest ball enclosing its vertices (for a simplex of both complexes the value `cechComplex` gives it, bit for bit; scale `'radius'`). |
| `DelaunayCechComplexOptions` | interface | Options of `delaunayCechComplex`. |
| `Diagram` | interface | A persistence diagram. |
| `diagramBottleneck` | function | The exact bottleneck distance (L∞ ground metric) between two persistence diagrams of one homology dimension, with an optimal matching. |
| `DiagramMatching` | interface | Result of the diagram distances. |
| `diagramWasserstein` | function | Dense finite-point costs are limited to 16,777,216 entries (128 MiB); larger requests throw `RangeError` before allocation. |
| `DiagramWassersteinOptions` | interface | Options of `diagramWasserstein`. |
| `DistanceMatrix` | interface | A dense `n × n` distance matrix, row-major; only the strict lower triangle (`distances[i·n + j]`, `i > j`) is read. |
| `EllipsoidAxes` | type | The semi-axes of the ellipsoids: a tangent-to-normal ratio `q >= 1` (arXiv:2408.11450 §2.1; the `d − 1` tangent semi-axes have length 1, the normal one `1/q`), or `'pca'`, the semi-axes from the normalized local singular values with a 1e-4 floor (the paper's Appendix 8.1). |
| `ellipsoidCechComplex` | function | The ellipsoidal Čech complex, a nerve (arXiv:2606.01548, Giunti, Hill, Ye): the ellipsoids of `ellipsoidRipsComplex`, but a simplex enters only when the ellipsoids of all its vertices share a point, at the smallest radius at which they do (scale `'radius'`). |
| `EllipsoidCechComplexOptions` | interface | Options of `ellipsoidCechComplex`. |
| `ellipsoidCechPersistence` | function | The persistence of `ellipsoidCechComplex`, built and reduced in one call: homology up to `maxSimplexDim`. |
| `EllipsoidCechPersistenceOptions` | interface | Options of `ellipsoidCechPersistence`. |
| `EllipsoidGeometry` | interface | The ellipsoid fitted at one point, for drawing. |
| `EllipsoidOptions` | interface | Options of `ellipsoids`, shared by the ellipsoid complexes. |
| `ellipsoidRipsComplex` | function | The Rips-type ellipsoid complex of points in two or three dimensions (arXiv:2408.11450, Canova, Kališnik, Moser, Rieck, Žegarac): each point gets an ellipsoid from a local PCA frame, an edge appears when two ellipsoids first touch, and higher simplices come from flag expansion. |
| `EllipsoidRipsComplexOptions` | interface | Options of `ellipsoidRipsComplex`. |
| `ellipsoidRipsPersistence` | function | The persistence of `ellipsoidRipsComplex`, built and reduced in one call: homology up to `maxSimplexDim`. |
| `EllipsoidRipsPersistenceOptions` | interface | Options of `ellipsoidRipsPersistence`. |
| `ellipsoids` | function | The ellipsoids the two ellipsoid complexes fit at every point (the same fitting, so a drawing matches the complex), for renderers that draw them. |
| `flatten` | function | A `{ vertices, filtration }[]` list as a `Complex` (same order of the simplices, each simplex's vertices sorted increasing), on `scale` (default `'value'`): the inverse of `materialize` on a complex, for handing object lists to the functions that take a complex. |
| `FlattenableComplex` | interface | The complex of `alphaComplex` or `delaunayCechComplex`. |
| `Flattened` | interface | What `flatTolerance` did to a cloud: it was projected onto its least-squares line (`rank` 1) or plane (`rank` 2), and no point moved farther than `maxDistance` (input units, computed in double). |
| `Grid` | interface | An image or a volume: `values` row-major in NumPy's order, the last axis fastest. |
| `ImageBounds` | interface | The region of the (birth, persistence) plane a persistence image covers. |
| `insertOp` | function | Insert cell `cell` of dimension `dim` with faces `boundary`, at `value` if given. |
| `InsertOp` | interface | An insertion of a cell into a zigzag (made by `insertOp`). |
| `isLoaded` | function | Whether the module is loaded (a `load` has resolved and no `unload` followed). |
| `kFoldCoverComplex` | function | The k-fold cover complex of unweighted points in three dimensions: the order-k Delaunay mosaic filtered by the squared radius function (scale `'squaredRadius'`), the exact nerve of the k-fold cover, so its persistence is the k-fold cover's (Edelsbrunner and Osang, "The Multi-cover Persistence of Euclidean Balls", SoCG 2018). |
| `KFoldCoverComplex` | interface | The k-fold cover complex: the complex, the k-subset of the input each vertex stands for, and the diagnostics. |
| `KFoldCoverComplexOptions` | interface | Options of `kFoldCoverComplex`. |
| `KFoldCoverDiagnostics` | interface | Numerical diagnostics of the k-fold cover builder. |
| `kFoldCoverPersistence` | function | The persistence of `kFoldCoverComplex`, built and reduced in one call: homology up to `maxSimplexDim`. |
| `KFoldCoverPersistenceOptions` | interface | Options of `kFoldCoverPersistence`. |
| `load` | function | Load the module. |
| `LoadSource` | type | Where `load` reads a module from: a URL or request, a fetch `Response` (or a promise of one), the bytes, or a compiled `WebAssembly.Module`. |
| `materialize` | function | Objects from typed arrays, built only when asked for, for drawing small results: a complex as `{ vertices, filtration }[]` (same order, same vertex order); volume-optimal cycles as `VolumeOptimalCycle`[]; Rips representatives as `RipsRepresentative`[]. |
| `PackedZigzag` | interface | Packed zigzag operations, without one JavaScript object per operation. |
| `persistence` | function | The persistence diagram of a filtered simplicial complex: one a builder returned, or one the caller builds as `{ vertices, offsets, filtrations }` (`scale` is read when present, `'value'` otherwise). |
| `persistenceImage` | function | The persistence image of one dimension's pairs (Adams et al., JMLR 18, 2017): each finite pair with `death > birth` adds `persistence^weightPower` times a Gaussian of standard deviation `sigma` centred at `(birth, persistence)`, evaluated at the pixel centres (the Rust core, rust/tda-core/src/representations/image.rs; each pixel's terms are added in the order of the pairs, as the C++ it replaced did). |
| `PersistenceImage` | interface | A persistence image: the pixel values row-major, `shape: [rows, columns]`, and the region covered. |
| `PersistenceImageOptions` | interface | Options of `persistenceImage`. |
| `persistenceLandscape` | function | The persistence landscape of one dimension's pairs `[birth, death, …]`: `λ_k(t)` is the k-th largest of `max(0, min(t − birth, death − t))` over the finite pairs, counted with multiplicity (0 when fewer than k pairs hold `t` strictly inside). |
| `PersistenceLandscapeOptions` | interface | Options of `persistenceLandscape`. |
| `PersistenceOptions` | interface | Options of `persistence`. |
| `pointCloud` | function | A point cloud from one array of coordinates per point. |
| `PointCloud` | interface | A point cloud: `n` points of `d` coordinates, row-major (`coords[i·d + c]`). |
| `removeOp` | function | Remove cell `cell`, at `value` if given. |
| `RemoveOp` | interface | A removal of a cell from a zigzag (made by `removeOp`). |
| `RepresentativesOptions` | interface | Which representatives `ripsPersistence` returns, and of which dimensions. |
| `ripsComplex` | function | The Vietoris–Rips complex of a point cloud or of a distance matrix: every point a vertex at 0, every pair at distance `<= maxEdgeLength` an edge at that distance, every clique of up to `maxSimplexDim + 1` points a simplex at its longest edge. |
| `RipsComplexOptions` | interface | Options of `ripsComplex`. |
| `ripsPersistence` | function | The Vietoris–Rips persistence diagram of a point cloud or of a distance matrix, H_0 to H_maxDim, by the Rust core without building the complex (persistent cohomology with clearing, implicit coboundaries and apparent pairs, after Bauer's Ripser; an edge collapse before H_2 and up). |
| `RipsPersistence` | interface | A Rips diagram, with the representatives when asked for. |
| `RipsPersistenceOptions` | interface | Options of `ripsPersistence`. |
| `RipsRepresentative` | interface | One representative of a Rips pair as an object (what `materialize` builds from `RipsRepresentatives`). |
| `RipsRepresentatives` | interface | The representatives of the pairs of a Rips diagram, as typed arrays (`materialize()` builds the objects). |
| `Scale` | type | The quantity a filtration's values measure, carried by every complex and diagram. |
| `Simplex` | interface | One simplex as an object (what `materialize` builds from a `Complex`). |
| `unload` | function | Drop the module, so that its memory (which wasm never shrinks) can be reclaimed once nothing else refers to it. |
| `Vec` | type | Weights, matrices and values: a `Float64Array`, or an array of numbers (converted). |
| `version` | function | The package version the loaded module was built as (equal to the package's). |
| `VolumeOptimalCycle` | interface | One volume-optimal cycle as an object (what `materialize` builds from `VolumeOptimalCycles`). |
| `volumeOptimalCycles` | function | Experimental: volume-optimal cycles of `H_dim`, by the merge-tree / Alexander-duality method of Obayashi (2018, arXiv:1712.05103, §5; clean-room, no HomCloud code). |
| `VolumeOptimalCycles` | interface | Volume-optimal cycles as typed arrays (`materialize()` builds the objects). |
| `VolumeOptimalCyclesOptions` | interface | Options of `volumeOptimalCycles`. |
| `wingComplex` | function | The curvature-adaptive wing complex of a planar point cloud, a flag complex (not a nerve), written from Weng and Zhao, AIMS Mathematics 11(1):785–809, 2026 (no reference implementation is available). |
| `WingComplexOptions` | interface | Options of `wingComplex`. |
| `WingGeometry` | interface | One wing of the wing complex, for drawing; the same normals the complex uses, so a drawing matches the diagram. |
| `WingNormalSource` | type | How the unit normal α a wing was built from was obtained: `'supplied'` (the caller's, normalised), `'osculating'` (an osculating-circle fit on the k nearest neighbours, Eq. 3.1 of Weng–Zhao 2026), `'tangent'` (the fit was singular or its radius exceeded 1e6 times the local scale, so the 90° rotation of the PCA tangent pointing away from the neighbourhood centroid), or `'isolated'` (no neighbours: `+e_x`, a placeholder). |
| `WingOptions` | interface | Options of `wings`, shared by the wing complex. |
| `wingPersistence` | function | The persistence of `wingComplex`, built and reduced in one call: homology up to `maxSimplexDim`. |
| `WingPersistenceOptions` | interface | Options of `wingPersistence`. |
| `wings` | function | The wings `wingComplex` builds, for renderers that draw them. |
| `witnessComplex` | function | The Euclidean (relaxed weak) witness complex of a point cloud (de Silva and Carlsson 2004, relaxed as by Boissonnat, Guibas and Oudot 2009, on squared distances): a set of landmarks is a simplex at the smallest `a <= maxSquaredRelaxation` at which it and its faces are a-witnessed, a witness w a-witnessing it when its squared distance to the farthest of them is at most `a` more than its squared distance to the nearest other landmark (scale `'squaredRelaxation'`). |
| `WitnessComplexOptions` | interface | Options of `witnessComplex`. |
| `ZigzagOp` | type | One operation of a zigzag. |
| `zigzagPersistence` | function | Zigzag persistence of a sequence of insertions and removals of cells, by the FastZigzag conversion of Dey and Hou ("Fast Computation of Zigzag Persistence", ESA 2022, arXiv:2204.11080): the zigzag becomes one ordinary filtration of the cone over a non-repetitive copy of it, reduced over Z/2 and read back as zigzag intervals (docs/ZIGZAG_BACKEND.md). |
| `ZigzagPersistence` | interface | The diagram of a zigzag. |
| `ZigzagPersistenceOptions` | interface | Options of `zigzagPersistence`. |

#### Loading (`@topolab/tda-wasm`)

One module per thread: `load()` once, then plain calls. Every function that needs the module throws an `Error` until `load()` resolves; `pointCloud`, `materialize`, `flatten`, `insertOp` and `removeOp` are pure TypeScript and need none.

##### `load(source?)`

```typescript
load(source?: LoadSource): Promise<void>
```

Load the module. Without `source` it is read from `tda.wasm` next to the package's code (`@topolab/tda-wasm/tda.wasm`): from the file in Node, by `fetch` in a browser, where bundlers that understand `new URL(…, import.meta.url)` resolve it. Nothing is written to `globalThis`.

Calling `load` again while a load is in progress or done returns the same promise and ignores `source`; a failed load is not kept, so a later call can retry with a corrected source.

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

#### Point clouds and objects (`@topolab/tda-wasm`)

##### `pointCloud(rows)`

```typescript
pointCloud(rows: ArrayLike<ArrayLike<number>>): PointCloud
```

A point cloud from one array of coordinates per point. Every row must have the same positive length `d`.

##### `materialize(complex)`

```typescript
materialize(complex: ComplexLike): Simplex[]
materialize(cycles: VolumeOptimalCycles): VolumeOptimalCycle[]
materialize(representatives: RipsRepresentatives): RipsRepresentative[]
```

Objects from typed arrays, built only when asked for, for drawing small results: a complex as `{ vertices, filtration }[]` (same order, same vertex order); volume-optimal cycles as `VolumeOptimalCycle`[]; Rips representatives as `RipsRepresentative`[].

##### `flatten(simplices, scale?)`

```typescript
flatten(simplices: Simplex[], scale?: Scale): Complex
```

A `{ vertices, filtration }[]` list as a `Complex` (same order of the simplices, each simplex's vertices sorted increasing), on `scale` (default `'value'`): the inverse of `materialize` on a complex, for handing object lists to the functions that take a complex. Vertex ids must be integers that fit 32 bits, distinct within a simplex, and values numbers; anything else is refused rather than truncated.

#### Complexes (`@topolab/tda-wasm`)

Each returns a filtered complex as typed arrays with the scale its values measure (`Complex`), simplices in the documented order: value, then dimension, then lexicographic on the increasing vertex lists, each simplex listing its vertices in increasing order. Read the scale before comparing values across builders.

##### `ripsComplex(points_, opts)`

```typescript
ripsComplex(points_: PointCloud | DistanceMatrix, opts: RipsComplexOptions): Complex
```

The Vietoris–Rips complex of a point cloud or of a distance matrix: every point a vertex at 0, every pair at distance `<= maxEdgeLength` an edge at that distance, every clique of up to `maxSimplexDim + 1` points a simplex at its longest edge. Built by the Rust core (clique enumeration over a sorted neighbour graph); distances in double precision in GUDHI's order, so the values are GUDHI's `Rips_complex`'s, bit for bit. A distance matrix is read in its strict lower triangle, as GUDHI reads it; its entries must not be NaN or negative (`Infinity` is an absent edge). Complexes above 2^25 simplices are refused (an `Error`). Values on the `'edgeLength'` scale.

Options (`RipsComplexOptions`):

- `maxEdgeLength: number` — Largest edge kept, positive (`Infinity` keeps every pair). Required.
- `maxSimplexDim?: number` — Largest simplex dimension, a non-negative integer. Default 3.

Honesty: `WASM_HONESTY.md` § Implementation facts: **Rips**, **Emission order**

##### `cechComplex(points_, opts)`

```typescript
cechComplex(points_: PointCloud, opts: CechComplexOptions): Complex
```

The Čech complex of a point cloud (at least 2 points): every vertex set whose smallest enclosing ball has radius `<= maxRadius`, up to `maxSimplexDim`, valued by that radius (exact geometry; scale `'radius'`). It grows combinatorially; `cechPersistence` computes its diagram from the far smaller Delaunay–Čech complex for points in dimension 1 to 3. The output is a filtration `persistence` accepts: where the input's ties are not exact in double precision, rounding can put a face a few ulps above a coface, and the builder raises such a coface to its faces' values (a face is never lowered; WASM_HONESTY.md, row "Čech: filtration monotonicity").

Options (`CechComplexOptions`):

- `maxRadius: number` — Largest radius of a smallest enclosing ball, positive (`Infinity` allowed). Required.
- `maxSimplexDim?: number` — Largest simplex dimension, a non-negative integer. Default 3.

Honesty: `WASM_HONESTY.md` § Implementation facts: **Geometry provenance**, **Čech: filtration monotonicity**

##### `delaunayCechComplex(points_, opts)`

```typescript
delaunayCechComplex(points_: PointCloud, opts: DelaunayCechComplexOptions): FlattenableComplex
```

The Delaunay–Čech complex of points in dimension 1, 2 or 3: every face of the Delaunay triangulation, valued by the radius of the smallest ball enclosing its vertices (for a simplex of both complexes the value `cechComplex` gives it, bit for bit; scale `'radius'`). Its diagram is the Čech complex's, from a far smaller complex. Repeated points keep their first copy. Cospherical points are triangulated by exact predicates with a symbolic perturbation of fixed priority, so the complex is a pure function of the input.

Options (`DelaunayCechComplexOptions`):

- `maxRadius: number` — Largest enclosing-ball radius kept, positive (`Infinity` keeps the whole triangulation). Required.
- `maxSimplexDim?: number` — Largest simplex dimension, a non-negative integer. Default 3 (the triangulation has none above the point dimension).
- `flatTolerance?: number` — Opt-in flattening, a finite number `>= 0`; default off. A cloud in 2 or 3 dimensions of full exact affine rank whose least-squares line (tried first) or plane moves no point farther than `flatTolerance` times its extent (the largest distance from the centroid) is projected onto it, and the result is the exact Delaunay–Čech complex of the projected points, with `flattened`. Exactly flat input is never changed.

Honesty: `WASM_HONESTY.md` § Implementation facts: **Delaunay–Čech**, **Geometry provenance**

##### `alphaComplex(points_, opts?)`

```typescript
alphaComplex(points_: PointCloud, opts?: AlphaComplexOptions): FlattenableComplex
```

The (weighted) alpha complex of points in three dimensions, over their exact regular triangulation: values are squared radii (scale `'squaredRadius'`), a vertex at minus its weight. Of the points at one position the heaviest is the vertex (the smallest index on a tie); the others are hidden, as are points whose power cell is empty. Without a cutoff, near-degenerate input can end with astronomically large values for the last tetrahedra, genuine values but rarely wanted; the filtration is monotone, so a cutoff leaves a closed complex.

Options (`AlphaComplexOptions`):

- `weights?: Float64Array<ArrayBufferLike> | number[]` — The weight of each point, a squared radius (finite, non-negative): the regular triangulation's weight, not a coordinate. Default: all 0, the unweighted alpha complex.
- `maxSquaredRadius?: number` — Drop the simplices valued above this squared radius, positive (`Infinity` keeps all). Default `Infinity`.
- `flatTolerance?: number` — Opt-in flattening, a finite number `>= 0`; default off. A cloud of full exact affine rank whose least-squares line (tried first) or plane moves no point farther than `flatTolerance` times its extent (the largest distance from the centroid) is projected onto it, and the result is the exact (weighted) alpha complex of the projected points, weights unchanged, with `flattened`. Exactly flat input is never changed.

Honesty: `WASM_HONESTY.md` § Implementation facts: **Alpha**, **Alpha cutoff**, **Geometry provenance**

##### `coupledAlphaComplex(points_, opts)`

```typescript
coupledAlphaComplex(points_: PointCloud, opts: CoupledAlphaComplexOptions): Complex
```

The coupled alpha complex of a planar two-colour point cloud: the nerve of the sets `B(p, r) ∩ Vor(p, points of p's colour)` (closed balls cut by each colour's own Voronoi cells; Reani and Bobrowski, "A Coupled Alpha Complex", Definition 3.1). A simplex is born at the smallest squared radius at which its vertices' sets meet (scale `'squaredRadius'`). The simplices whose vertices all have colour 0 form the alpha complex of the survivors, with that complex's values up to rounding, and the whole complex has, at every radius, the homotopy type of the union of all the balls, so the two rows of a commutative ladder come from one call (see docs/COUPLED_ALPHA_2D.md). Vertex ids are input indices, coincident points included. No flag completion and no perturbation.

Bounded by design: at most 24 points and simplices up to dimension 3, each birth found by enumerating every candidate minimizer of a planar convex problem in IEEE binary128 (quadruple precision, in software). Dimension 3 holds the whole nerve for generic input; dimension 2 suffices for H0, H1 and their inclusion maps. Cell membership uses a relative tolerance of 1e-12 after the input is translated and scaled to unit size.

There is no `coupledAlphaPersistence`: the whole complex has the homotopy type of the union of all the balls (the diagram of the planar alpha complex of all the points), and its use is the inclusion of the survivors' subcomplex, which `persistence` of either complex does not give.

Options (`CoupledAlphaComplexOptions`):

- `colors: ArrayLike<number>` — One colour per point: 0 for a survivor, 1 for a deleted point. Required.
- `maxSquaredRadius?: number` — Inclusive cutoff on the squared radius, non-negative (0 keeps the vertices and the simplices of coincident points). Default `Infinity`.
- `maxSimplexDim?: number` — Largest simplex dimension, an integer from 0 to 3. Default 3.

Honesty: `WASM_HONESTY.md` § Implementation facts: **Coupled alpha**

##### `witnessComplex(points_, opts)`

```typescript
witnessComplex(points_: PointCloud, opts: WitnessComplexOptions): Complex
```

The Euclidean (relaxed weak) witness complex of a point cloud (de Silva and Carlsson 2004, relaxed as by Boissonnat, Guibas and Oudot 2009, on squared distances): a set of landmarks is a simplex at the smallest `a <= maxSquaredRelaxation` at which it and its faces are a-witnessed, a witness w a-witnessing it when its squared distance to the farthest of them is at most `a` more than its squared distance to the nearest other landmark (scale `'squaredRelaxation'`). Landmarks are chosen by deterministic farthest-point sampling; vertex ids index the landmarks in selection order, not the input points. The strong witness complex is not implemented.

Options (`WitnessComplexOptions`):

- `landmarks: number` — The number of landmarks, chosen by farthest-point sampling, a positive integer. Required.
- `maxSquaredRelaxation: number` — The largest relaxation `a` (a squared length), non-negative. Required.
- `maxSimplexDim?: number` — Largest simplex dimension, a non-negative integer. Default 3.

Honesty: `WASM_HONESTY.md` § Implementation facts: **Witness**

##### `kFoldCoverComplex(points_, opts)`

```typescript
kFoldCoverComplex(points_: PointCloud, opts: KFoldCoverComplexOptions): KFoldCoverComplex
```

The k-fold cover complex of unweighted points in three dimensions: the order-k Delaunay mosaic filtered by the squared radius function (scale `'squaredRadius'`), the exact nerve of the k-fold cover, so its persistence is the k-fold cover's (Edelsbrunner and Osang, "The Multi-cover Persistence of Euclidean Balls", SoCG 2018). `k = 1` is the alpha complex. The input must be genuinely three-dimensional and must not repeat a point; exactly cospherical input that makes two order-k sites coincide (an integer grid from `k = 2`) is refused: perturb it. The mosaic is a pure function of the input.

Options (`KFoldCoverComplexOptions`):

- `k: number` — The cover multiplicity, a positive integer (at least `k + 3` points are needed). Required.
- `maxSquaredRadius?: number` — Drop the simplices valued above this squared radius, positive (`Infinity` keeps all). Default `Infinity`.
- `maxSimplexDim?: number` — Largest simplex dimension, a non-negative integer. Default 3 (the mosaic's own dimension).

Honesty: `WASM_HONESTY.md` § Implementation facts: **k-fold cover**, **k-fold cover degeneracy**, **k-fold cover: what it refuses**

##### `ellipsoidRipsComplex(points_, opts)`

```typescript
ellipsoidRipsComplex(points_: PointCloud, opts: EllipsoidRipsComplexOptions): Complex
```

The Rips-type ellipsoid complex of points in two or three dimensions (arXiv:2408.11450, Canova, Kališnik, Moser, Rieck, Žegarac): each point gets an ellipsoid from a local PCA frame, an edge appears when two ellipsoids first touch, and higher simplices come from flag expansion. A flag complex, as the paper builds it (Definition 2.2), not a nerve. Values are twice the birth radius, on the Rips scale (`'edgeLength'`), so `axes: 1` (balls) reproduces `ripsComplex`.

Options (`EllipsoidRipsComplexOptions`):

- `maxEdgeLength?: number` — Drop the simplices valued above this edge length, positive (`Infinity` keeps all). Default `Infinity`.
- `maxSimplexDim?: number` — Largest simplex dimension, a non-negative integer. Default 2.
- `neighbors: number` — The local PCA neighbourhood size, an integer `>= 2` (it counts the point itself and is clamped to the number of points). Required.
- `axes: EllipsoidAxes` — The semi-axes: a ratio `>= 1` or `'pca'`. Required.

Honesty: `WASM_HONESTY.md` § Implementation facts: **Ellipsoid complex**, **Ellipsoid solver**, **q = 1 equals Rips**

##### `ellipsoidCechComplex(points_, opts)`

```typescript
ellipsoidCechComplex(points_: PointCloud, opts: EllipsoidCechComplexOptions): Complex
```

The ellipsoidal Čech complex, a nerve (arXiv:2606.01548, Giunti, Hill, Ye): the ellipsoids of `ellipsoidRipsComplex`, but a simplex enters only when the ellipsoids of all its vertices share a point, at the smallest radius at which they do (scale `'radius'`). The ellipsoids are convex, so the cover is good and the nerve lemma applies: its persistence is the persistence of the growing union of ellipsoids. It is a subcomplex of `ellipsoidRipsComplex` on the same input, each shared simplex born no earlier here (at half the value, on the radius scale), and `axes: 1` reproduces `cechComplex`.

Options (`EllipsoidCechComplexOptions`):

- `maxRadius?: number` — Drop the simplices valued above this radius, positive (`Infinity` keeps all). Default `Infinity`; without one every triple reaches the solver, so pass one.
- `maxSimplexDim?: number` — Largest simplex dimension, a non-negative integer. Default 2.
- `neighbors: number` — The local PCA neighbourhood size, an integer `>= 2` (it counts the point itself and is clamped to the number of points). Required.
- `axes: EllipsoidAxes` — The semi-axes: a ratio `>= 1` or `'pca'`. Required.

Honesty: `WASM_HONESTY.md` § Implementation facts: **Ellipsoidal Čech complex**, **Ellipsoidal Čech solver**, **Ellipsoidal Čech: filtration monotonicity**

##### `wingComplex(points_, opts)`

```typescript
wingComplex(points_: PointCloud, opts: WingComplexOptions): Complex
```

The curvature-adaptive wing complex of a planar point cloud, a flag complex (not a nerve), written from Weng and Zhao, AIMS Mathematics 11(1):785–809, 2026 (no reference implementation is available). Pair births are analytic; the 1-skeleton is expanded to a flag complex by the Rust core. Values on the wing scale ε (`'epsilon'`).

Options (`WingComplexOptions`):

- `maxEpsilon?: number` — Drop the edges born above this ε, positive. Default `Infinity`.
- `maxSimplexDim?: number` — Largest simplex dimension, a non-negative integer. Default 3.
- `q: number` — The spine ratio q (spine half-length over wing length), in [0, 1]. Required.
- `theta: number` — The wing angle θ, in (0, π/2]. Required.
- `normals: number | Float64Array<ArrayBufferLike> | number[]` — The unit normal at every point, `[x0, y0, x1, y1, …]`, or the number of nearest neighbours (an integer `>= 2`) from which to estimate them by an osculating-circle fit. Required.

Honesty: `WASM_HONESTY.md` § Implementation facts: **Wing**

##### `boxFiltration(points_, opts)`

```typescript
boxFiltration(points_: PointCloud, opts: BoxFiltrationOptions): BoxFiltration
```

The box filtration of points in two or three dimensions, a nerve (Alvarado, Gupta and Krishnamoorthy, arXiv:2404.05859): every point starts as a degenerate box and grows, a step at a time, inside the ℓ∞ ball of radius `j · stepSize` around itself (scale `'growthRadius'`), following the paper's rule: growth is worth taking when it covers other points (each worth `growth`) for less than it costs in added width (each unit worth `1 − growth`). Simplices are born when their boxes first intersect; boxes have the Helly property, so the flag complex of the intersection graph is the nerve and the nerve theorem applies.

Every value is a multiple of `stepSize`: compare diagrams only at equal `stepSize`. Deterministic, bit for bit: the steps are integer and the intersection tests exact. Duplicate, collinear and coincident points are accepted.

Options (`BoxFiltrationOptions`):

- `stepSize: number` — π > 0, finite: the growth increment and the grid of values. Required.
- `growth: number` — The growth aggressiveness, in [0, 1]: 0 never grows (the discrete complex); 1 grows every box to its whole neighbourhood (the ℓ∞ Rips filtration on the grid). The paper's experiments use about 0.5. Required.
- `maxSteps?: number` — Stop after this many steps, a positive integer. Default: the paper's m, the first step whose neighbourhood covers the whole cloud.
- `maxSimplexDim?: number` — Largest simplex dimension, a non-negative integer. Default 3.
- `boxes?: boolean` — Also return every box at every step, `(numSteps + 1) · n` records. Default `false`.

Honesty: `WASM_HONESTY.md` § Implementation facts: **Box filtration**, **Box filtration: quantization**, **Box filtration: what it accepts**

##### `cubicalComplex(image)`

```typescript
cubicalComplex(image: Grid): CubicalComplex
```

Every cell of the cubical complex of an image or a volume, T-construction (each value on a top-dimensional cell, every lower cell at the smallest value of the top cells containing it), by the Rust core: the cells, values and order of GUDHI's `Bitmap_cubical_complex`.

Honesty: `WASM_HONESTY.md` § Implementation facts: **Cubical cells**, **Cubical axis order**

#### Shapes for drawing (`@topolab/tda-wasm`)

##### `ellipsoids(points_, opts)`

```typescript
ellipsoids(points_: PointCloud, opts: EllipsoidOptions): EllipsoidGeometry[]
```

The ellipsoids the two ellipsoid complexes fit at every point (the same fitting, so a drawing matches the complex), for renderers that draw them.

Options (`EllipsoidOptions`):

- `neighbors: number` — The local PCA neighbourhood size, an integer `>= 2` (it counts the point itself and is clamped to the number of points). Required.
- `axes: EllipsoidAxes` — The semi-axes: a ratio `>= 1` or `'pca'`. Required.

Honesty: `WASM_HONESTY.md` § Implementation facts: **Ellipsoid complex**, **Ellipsoid oracles**

##### `wings(points_, opts)`

```typescript
wings(points_: PointCloud, opts: WingOptions): WingGeometry[]
```

The wings `wingComplex` builds, for renderers that draw them.

Options (`WingOptions`):

- `q: number` — The spine ratio q (spine half-length over wing length), in [0, 1]. Required.
- `theta: number` — The wing angle θ, in (0, π/2]. Required.
- `normals: number | Float64Array<ArrayBufferLike> | number[]` — The unit normal at every point, `[x0, y0, x1, y1, …]`, or the number of nearest neighbours (an integer `>= 2`) from which to estimate them by an osculating-circle fit. Required.

Honesty: `WASM_HONESTY.md` § Implementation facts: **Wing**

#### Persistence (`@topolab/tda-wasm`)

Each returns a diagram `{ pairs, scale, coeff }`, `pairs[k]` the pairs of `H_k` as `[birth, death, …]`, essential classes with `death = Infinity`. A builder's `…Persistence` function builds and reduces in one call and takes the builder's options plus `coeff` and `complex`.

##### `persistence(complex, opts?)`

```typescript
persistence(complex: ComplexLike, opts?: PersistenceOptions): Diagram
```

The persistence diagram of a filtered simplicial complex: one a builder returned, or one the caller builds as `{ vertices, offsets, filtrations }` (`scale` is read when present, `'value'` otherwise).

The complex must be closed (every face of every simplex listed, its vertices included) and monotone (no face valued above a coface); no simplex may be listed twice or list a vertex twice, and no value may be NaN (`Infinity`, `-Infinity` and `-0` are fine). Anything else is a `RangeError` naming the simplex. Vertex ids are any 32-bit integers; vertex order within a simplex and simplex order do not matter.

The Rust core puts the simplices in the documented order and its reducer (rust/tda-core/src/persistence) computes the pairs over `Z/coeff`, in every dimension up to the complex's top one (an empty complex has an empty diagram). Within a dimension the finite pairs come in the order of their death simplex, then the essential classes in the order of their birth simplex: an order that depends on the complex only.

Options (`PersistenceOptions`):

- `coeff?: number` — The prime `p` of the coefficient field `Z/p`, from 2 to `2^31 − 1`. Default 2.
- `minPersistence?: number` — Leave out the finite pairs with `death − birth <= minPersistence` (GUDHI's `min_persistence`); essential pairs are always kept. A finite number `>= 0`. Default 0: only the pairs of length zero are left out. `1e-12` removes the bars one ulp long that rounding leaves on symmetric input such as a lattice.

Honesty: `WASM_HONESTY.md` § Implementation facts: **Persistence of explicit complexes**

##### `ripsPersistence(points_, opts?)`

```typescript
ripsPersistence(points_: PointCloud | DistanceMatrix, opts?: RipsPersistenceOptions): RipsPersistence
```

The Vietoris–Rips persistence diagram of a point cloud or of a distance matrix, H_0 to H_maxDim, by the Rust core without building the complex (persistent cohomology with clearing, implicit coboundaries and apparent pairs, after Bauer's Ripser; an edge collapse before H_2 and up). Distances are computed in double precision in GUDHI's order, so the diagram is GUDHI's, value for value, on dimensions 0 to `maxDim`; the classes a truncated complex reports in dimension `maxDim + 1` are not reported. A distance matrix is read in its strict lower triangle; `Infinity` entries are absent edges and entries must be non-negative. Within a dimension the pairs come in the engine's order.

With `representatives`, the pairs (the same multiset, every value bit; the order within a dimension may differ) come with a representative cycle or cocycle each (`RipsRepresentatives`). Representatives are computed on the uncollapsed filtration, which is slower on dense filtrations in dimension 2 and up; past a working column of 256 MiB, cocycles are refused (an `Error`) and cycles are computed on the collapsed filtration instead (still cycles of the Rips complex, of the same bars).

Options (`RipsPersistenceOptions`):

- `maxDim?: number` — The highest homology dimension, an integer from 0 to 9. Default 1.
- `maxEdgeLength?: number` — Keep the simplices of diameter `<= maxEdgeLength`, non-negative. Default `Infinity`: the filtration is cut at the enclosing radius, past which every Rips complex is a cone, so no pair is lost.
- `coeff?: number` — The prime `p` of the coefficient field `Z/p`, from 2 to `2^31 − 1`. Default 2.
- `representatives?: boolean | RepresentativesOptions` — Also return a representative of every pair (`true` for the default `RepresentativesOptions`). Default `false`. The representatives of the pairs `minPersistence` leaves out are left out too.
- `minPersistence?: number` — Leave out the finite pairs with `death − birth <= minPersistence` (GUDHI's `min_persistence`); essential pairs are always kept. A finite number `>= 0`. Default 0: only the pairs of length zero are left out. `1e-12` removes the bars one ulp long that rounding leaves on symmetric input such as a lattice.

Honesty: `WASM_HONESTY.md` § Implementation facts: **Rips**, **Rips representatives**, **Rust core**, **Rust core: limits**

##### `cechPersistence(points_, opts)`

```typescript
cechPersistence(points_: PointCloud, opts: CechPersistenceOptions): BuilderPersistence<Complex>
```

The persistence of the Čech complex of a point cloud (`cechComplex`), built and reduced in one call. For points in dimension 1 to 3 it is computed on the Delaunay–Čech complex, whose diagram is the Čech complex's (Bauer and Edelsbrunner, Trans. AMS 2017), and `complex: true` returns that complex; above dimension 3 on the full Čech complex, whose values are monotone as built (see `cechComplex`). Homology up to `maxSimplexDim`; in that top dimension a truncated full Čech complex has classes only the truncation creates, the Delaunay–Čech complex none once `maxSimplexDim` reaches the point dimension.

Options (`CechPersistenceOptions`):

- `maxRadius: number` — Largest radius of a smallest enclosing ball, positive (`Infinity` allowed). Required.
- `maxSimplexDim?: number` — Largest simplex dimension, a non-negative integer. Default 3.
- `coeff?: number` — The prime `p` of the coefficient field `Z/p`, from 2 to `2^31 − 1`. Default 2.
- `complex?: boolean` — Also return the complex, as the builder returns it. Default `false`.
- `minPersistence?: number` — Leave out the finite pairs with `death − birth <= minPersistence` (GUDHI's `min_persistence`); essential pairs are always kept. A finite number `>= 0`. Default 0: only the pairs of length zero are left out. `1e-12` removes the bars one ulp long that rounding leaves on symmetric input such as a lattice.

Honesty: `WASM_HONESTY.md` § Implementation facts: **Delaunay–Čech**, **Geometry provenance**, **Čech: filtration monotonicity**

##### `alphaPersistence(points_, opts?)`

```typescript
alphaPersistence(points_: PointCloud, opts?: AlphaPersistenceOptions): AlphaPersistence
```

The persistence of `alphaComplex`, built and reduced in one call: homology up to dimension 3.

Options (`AlphaPersistenceOptions`):

- `weights?: Float64Array<ArrayBufferLike> | number[]` — The weight of each point, a squared radius (finite, non-negative): the regular triangulation's weight, not a coordinate. Default: all 0, the unweighted alpha complex.
- `maxSquaredRadius?: number` — Drop the simplices valued above this squared radius, positive (`Infinity` keeps all). Default `Infinity`.
- `flatTolerance?: number` — Opt-in flattening, a finite number `>= 0`; default off. A cloud of full exact affine rank whose least-squares line (tried first) or plane moves no point farther than `flatTolerance` times its extent (the largest distance from the centroid) is projected onto it, and the result is the exact (weighted) alpha complex of the projected points, weights unchanged, with `flattened`. Exactly flat input is never changed.
- `coeff?: number` — The prime `p` of the coefficient field `Z/p`, from 2 to `2^31 − 1`. Default 2.
- `complex?: boolean` — Also return the complex, as the builder returns it. Default `false`.
- `minPersistence?: number` — Leave out the finite pairs with `death − birth <= minPersistence` (GUDHI's `min_persistence`); essential pairs are always kept. A finite number `>= 0`. Default 0: only the pairs of length zero are left out. `1e-12` removes the bars one ulp long that rounding leaves on symmetric input such as a lattice.

Honesty: `WASM_HONESTY.md` § Implementation facts: **Alpha**, **Alpha persistence**

##### `kFoldCoverPersistence(points_, opts)`

```typescript
kFoldCoverPersistence(points_: PointCloud, opts: KFoldCoverPersistenceOptions): BuilderPersistence<KFoldCoverComplex>
```

The persistence of `kFoldCoverComplex`, built and reduced in one call: homology up to `maxSimplexDim`.

Options (`KFoldCoverPersistenceOptions`):

- `k: number` — The cover multiplicity, a positive integer (at least `k + 3` points are needed). Required.
- `maxSquaredRadius?: number` — Drop the simplices valued above this squared radius, positive (`Infinity` keeps all). Default `Infinity`.
- `maxSimplexDim?: number` — Largest simplex dimension, a non-negative integer. Default 3 (the mosaic's own dimension).
- `coeff?: number` — The prime `p` of the coefficient field `Z/p`, from 2 to `2^31 − 1`. Default 2.
- `complex?: boolean` — Also return the complex, as the builder returns it. Default `false`.
- `minPersistence?: number` — Leave out the finite pairs with `death − birth <= minPersistence` (GUDHI's `min_persistence`); essential pairs are always kept. A finite number `>= 0`. Default 0: only the pairs of length zero are left out. `1e-12` removes the bars one ulp long that rounding leaves on symmetric input such as a lattice.

Honesty: `WASM_HONESTY.md` § Implementation facts: **k-fold cover**

##### `ellipsoidRipsPersistence(points_, opts)`

```typescript
ellipsoidRipsPersistence(points_: PointCloud, opts: EllipsoidRipsPersistenceOptions): BuilderPersistence<Complex>
```

The persistence of `ellipsoidRipsComplex`, built and reduced in one call: homology up to `maxSimplexDim`.

Options (`EllipsoidRipsPersistenceOptions`):

- `maxEdgeLength?: number` — Drop the simplices valued above this edge length, positive (`Infinity` keeps all). Default `Infinity`.
- `maxSimplexDim?: number` — Largest simplex dimension, a non-negative integer. Default 2.
- `neighbors: number` — The local PCA neighbourhood size, an integer `>= 2` (it counts the point itself and is clamped to the number of points). Required.
- `axes: EllipsoidAxes` — The semi-axes: a ratio `>= 1` or `'pca'`. Required.
- `coeff?: number` — The prime `p` of the coefficient field `Z/p`, from 2 to `2^31 − 1`. Default 2.
- `complex?: boolean` — Also return the complex, as the builder returns it. Default `false`.
- `minPersistence?: number` — Leave out the finite pairs with `death − birth <= minPersistence` (GUDHI's `min_persistence`); essential pairs are always kept. A finite number `>= 0`. Default 0: only the pairs of length zero are left out. `1e-12` removes the bars one ulp long that rounding leaves on symmetric input such as a lattice.

Honesty: `WASM_HONESTY.md` § Implementation facts: **Ellipsoid complex**

##### `ellipsoidCechPersistence(points_, opts)`

```typescript
ellipsoidCechPersistence(points_: PointCloud, opts: EllipsoidCechPersistenceOptions): BuilderPersistence<Complex>
```

The persistence of `ellipsoidCechComplex`, built and reduced in one call: homology up to `maxSimplexDim`.

Options (`EllipsoidCechPersistenceOptions`):

- `maxRadius?: number` — Drop the simplices valued above this radius, positive (`Infinity` keeps all). Default `Infinity`; without one every triple reaches the solver, so pass one.
- `maxSimplexDim?: number` — Largest simplex dimension, a non-negative integer. Default 2.
- `neighbors: number` — The local PCA neighbourhood size, an integer `>= 2` (it counts the point itself and is clamped to the number of points). Required.
- `axes: EllipsoidAxes` — The semi-axes: a ratio `>= 1` or `'pca'`. Required.
- `coeff?: number` — The prime `p` of the coefficient field `Z/p`, from 2 to `2^31 − 1`. Default 2.
- `complex?: boolean` — Also return the complex, as the builder returns it. Default `false`.
- `minPersistence?: number` — Leave out the finite pairs with `death − birth <= minPersistence` (GUDHI's `min_persistence`); essential pairs are always kept. A finite number `>= 0`. Default 0: only the pairs of length zero are left out. `1e-12` removes the bars one ulp long that rounding leaves on symmetric input such as a lattice.

Honesty: `WASM_HONESTY.md` § Implementation facts: **Ellipsoidal Čech complex**

##### `wingPersistence(points_, opts)`

```typescript
wingPersistence(points_: PointCloud, opts: WingPersistenceOptions): BuilderPersistence<Complex>
```

The persistence of `wingComplex`, built and reduced in one call: homology up to `maxSimplexDim`.

Options (`WingPersistenceOptions`):

- `maxEpsilon?: number` — Drop the edges born above this ε, positive. Default `Infinity`.
- `maxSimplexDim?: number` — Largest simplex dimension, a non-negative integer. Default 3.
- `q: number` — The spine ratio q (spine half-length over wing length), in [0, 1]. Required.
- `theta: number` — The wing angle θ, in (0, π/2]. Required.
- `normals: number | Float64Array<ArrayBufferLike> | number[]` — The unit normal at every point, `[x0, y0, x1, y1, …]`, or the number of nearest neighbours (an integer `>= 2`) from which to estimate them by an osculating-circle fit. Required.
- `coeff?: number` — The prime `p` of the coefficient field `Z/p`, from 2 to `2^31 − 1`. Default 2.
- `complex?: boolean` — Also return the complex, as the builder returns it. Default `false`.
- `minPersistence?: number` — Leave out the finite pairs with `death − birth <= minPersistence` (GUDHI's `min_persistence`); essential pairs are always kept. A finite number `>= 0`. Default 0: only the pairs of length zero are left out. `1e-12` removes the bars one ulp long that rounding leaves on symmetric input such as a lattice.

Honesty: `WASM_HONESTY.md` § Implementation facts: **Wing**

##### `boxFiltrationPersistence(points_, opts)`

```typescript
boxFiltrationPersistence(points_: PointCloud, opts: BoxFiltrationPersistenceOptions): BuilderPersistence<BoxFiltration>
```

The persistence of `boxFiltration`, built and reduced in one call: homology up to `maxSimplexDim`.

Options (`BoxFiltrationPersistenceOptions`):

- `stepSize: number` — π > 0, finite: the growth increment and the grid of values. Required.
- `growth: number` — The growth aggressiveness, in [0, 1]: 0 never grows (the discrete complex); 1 grows every box to its whole neighbourhood (the ℓ∞ Rips filtration on the grid). The paper's experiments use about 0.5. Required.
- `maxSteps?: number` — Stop after this many steps, a positive integer. Default: the paper's m, the first step whose neighbourhood covers the whole cloud.
- `maxSimplexDim?: number` — Largest simplex dimension, a non-negative integer. Default 3.
- `boxes?: boolean` — Also return every box at every step, `(numSteps + 1) · n` records. Default `false`.
- `coeff?: number` — The prime `p` of the coefficient field `Z/p`, from 2 to `2^31 − 1`. Default 2.
- `complex?: boolean` — Also return the complex, as the builder returns it. Default `false`.
- `minPersistence?: number` — Leave out the finite pairs with `death − birth <= minPersistence` (GUDHI's `min_persistence`); essential pairs are always kept. A finite number `>= 0`. Default 0: only the pairs of length zero are left out. `1e-12` removes the bars one ulp long that rounding leaves on symmetric input such as a lattice.

Honesty: `WASM_HONESTY.md` § Implementation facts: **Box filtration**, **Box filtration: quantization**

##### `cubicalPersistence(image, opts?)`

```typescript
cubicalPersistence(image: Grid, opts?: CubicalPersistenceOptions): Diagram
```

The sublevel-set persistence diagram of an image or a volume, homology up to the number of axes. 2-D and 3-D grids run the Rust core (union-find with Alexander duality; H1 of volumes by a cohomology reduction over `Z/coeff`); other grids (up to 16 axes) run the Rust core's reducer (rust/tda-core/src/persistence) over its cells. The T diagram is GUDHI's bitmap complex's in every case (its test oracle), up to the sign of a zero on input holding both -0 and +0; within a dimension the pairs come in the engine's order. In 2-D the field does not change the diagram.

Options (`CubicalPersistenceOptions`):

- `construction?: "T" | "V"` — `'T'` (default): each value sits on a top-dimensional cell (pixel, voxel) and every lower cell enters at the smallest value among the top cells containing it. `'V'` (2-D only): each value sits on a vertex and every cell enters at the largest value among its vertices. The names of Garin et al. 2020 and CubicalRipser.
- `coeff?: number` — The prime `p` of the coefficient field `Z/p`, from 2 to `2^31 − 1`. Default 2.
- `minPersistence?: number` — Leave out the finite pairs with `death − birth <= minPersistence` (GUDHI's `min_persistence`); essential pairs are always kept. A finite number `>= 0`. Default 0: only the pairs of length zero are left out. `1e-12` removes the bars one ulp long that rounding leaves on symmetric input such as a lattice.

Honesty: `WASM_HONESTY.md` § Implementation facts: **Cubical axis order**, **Rust core**, **Rust core: limits**

##### `zigzagPersistence(ops, opts?)`

```typescript
zigzagPersistence(ops: ZigzagOp[] | PackedZigzag, opts?: ZigzagPersistenceOptions): ZigzagPersistence
```

Zigzag persistence of a sequence of insertions and removals of cells, by the FastZigzag conversion of Dey and Hou ("Fast Computation of Zigzag Persistence", ESA 2022, arXiv:2204.11080): the zigzag becomes one ordinary filtration of the cone over a non-repetitive copy of it, reduced over Z/2 and read back as zigzag intervals (docs/ZIGZAG_BACKEND.md). Homology up to the highest cell dimension. Z/2 only; no representatives.

The operations must describe a zigzag of cell complexes, or the call is refused with a `RangeError` naming the operation: every face of an inserted cell is in the complex at that moment and has one dimension less; a vertex has no face, an edge two; a cell is not inserted while it is in the complex, nor removed while it is not or while a coface of it is. When the operations have values, the values must be monotone (all non-decreasing or all non-increasing) and not NaN; either every operation has a value or none has.

Options (`ZigzagPersistenceOptions`):

- `minPersistence?: number` — Leave out the finite bars with `death − birth <= minPersistence`, measured in the units the bars are reported in (GUDHI's `min_persistence`); bars alive after the last operation are always kept. When every operation has a value, the bars of `pairs` are measured on those values and `indexPairs` keeps every bar; otherwise the bars of `indexPairs` are measured in operations (a bar is at least one operation long, so `1` leaves out the bars that last one operation). A finite number `>= 0`. Default 0: nothing more is left out.

Honesty: `WASM_HONESTY.md` § Implementation facts: **Zigzag engine**, **Zigzag JSON**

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

##### `volumeOptimalCycles(complex, opts)`

```typescript
volumeOptimalCycles(complex: ComplexLike, opts: VolumeOptimalCyclesOptions): VolumeOptimalCycles
```

Experimental: volume-optimal cycles of `H_dim`, by the merge-tree / Alexander-duality method of Obayashi (2018, arXiv:1712.05103, §5; clean-room, no HomCloud code). Meaningful for triangulations of convex domains in R^(dim + 1), such as alpha complexes. With `pair`, the cycle of that one finite pair (or the pair echoed with `found[0] === 0`); without, every finite pair's (longer than `minPersistence`), sorted by birth then death. The engine orders and checks the complex itself (closed, values non-decreasing from face to coface; a simplex's vertices in any order, none listed twice). The general L1 problem and stable volumes are not implemented.

Options (`VolumeOptimalCyclesOptions`):

- `dim: number` — The homology dimension `n − 1` of a triangulation of a convex domain in R^n, a non-negative integer. Required.
- `pair?: [number, number]` — One finite pair `[birth, death]`: find its cycle only. Default: every finite pair.
- `minPersistence?: number` — Without `pair`, leave out the pairs with `death − birth <= minPersistence` and their cycles (GUDHI's `min_persistence`); `pair` itself is always answered. A finite number `>= 0`. Default 0.

Honesty: `WASM_HONESTY.md` § Implementation facts: **Volume-optimal cycles**

#### Reading diagrams (`@topolab/tda-wasm`)

Functions of one diagram, or of one homology dimension's pairs (`D.pairs[k]`), and the distances between two diagrams of one dimension: the code, signatures, checks and messages of `@topolab/ot-wasm`'s `diagramWasserstein` and `diagramBottleneck`.

##### `bettiNumbers(diagram, t)`

```typescript
bettiNumbers(diagram: Diagram, t: number): Uint32Array<ArrayBufferLike>
```

The Betti numbers at `t`, read off the diagram: entry `k` is the number of pairs of `H_k` with `birth <= t < death`, an essential class (death `Infinity`) counted at every `t >= birth`, `t = Infinity` included: the rank of `H_k` of the complex of the simplices valued `<= t`. One entry per dimension of the diagram. Computed by the Rust core (rust/tda-core/src/representations/betti.rs), by binary search in each dimension's sorted births and finite deaths.

Honesty: `WASM_HONESTY.md` § Implementation facts: **Betti numbers and curves**

##### `bettiCurve(diagram, grid)`

```typescript
bettiCurve(diagram: Diagram, grid: Vec): Uint32Array<ArrayBufferLike>[]
```

The Betti curves on `grid` (any order, no NaN): `curves[k][i]` is `bettiNumbers(diagram, grid[i])[k]`. One curve per dimension of the diagram, by binary search in the sorted births and deaths (the Rust core, as `bettiNumbers`).

Honesty: `WASM_HONESTY.md` § Implementation facts: **Betti numbers and curves**

##### `persistenceLandscape(pairs, opts)`

```typescript
persistenceLandscape(pairs: Vec, opts: PersistenceLandscapeOptions): Float64Array<ArrayBufferLike>[]
```

The persistence landscape of one dimension's pairs `[birth, death, …]`: `λ_k(t)` is the k-th largest of `max(0, min(t − birth, death − t))` over the finite pairs, counted with multiplicity (0 when fewer than k pairs hold `t` strictly inside). Essential pairs carry no tent. Returns `layers` arrays, `landscape[k − 1][i] = λ_k(grid[i])`. Each value is one tent evaluated as `min(t − birth, death − t)` (the Rust core, rust/tda-core/src/representations/landscape.rs), so the result does not depend on how the work is ordered.

Options (`PersistenceLandscapeOptions`):

- `grid: Vec` — The points at which to evaluate, finite, any order. Required.
- `layers?: number` — How many landscape functions, λ₁ … λ_layers, a positive integer (`layers · grid.length` at most 2^27). Default 1.

##### `persistenceImage(pairs, opts)`

```typescript
persistenceImage(pairs: Vec, opts: PersistenceImageOptions): PersistenceImage
```

The persistence image of one dimension's pairs (Adams et al., JMLR 18, 2017): each finite pair with `death > birth` adds `persistence^weightPower` times a Gaussian of standard deviation `sigma` centred at `(birth, persistence)`, evaluated at the pixel centres (the Rust core, rust/tda-core/src/representations/image.rs; each pixel's terms are added in the order of the pairs, as the C++ it replaced did). The result is a `Grid`-shaped image (it can be fed to `cubicalPersistence`).

Options (`PersistenceImageOptions`):

- `resolution: number | [number, number]` — Pixels: `n` for `n × n`, or `[rows, columns]`, NumPy's order (rows along persistence, columns along birth); at most 2^27 pixels. Required.
- `bounds?: "auto" | ImageBounds` — The region covered, or `'auto'` (default): the finite pairs' births and persistences padded by 10 %, persistence from 0.
- `sigma?: number` — The standard deviation of the Gaussian at each pair, positive and finite. Default 0.1.
- `weightPower?: number` — A pair weighs `persistence^weightPower`, finite. Default 1.

##### `diagramWasserstein(D, E, opts)`

```typescript
diagramWasserstein(D: Vec, E: Vec, opts: DiagramWassersteinOptions): DiagramMatching
```

Dense finite-point costs are limited to 16,777,216 entries (128 MiB); larger requests throw `RangeError` before allocation.

The exact Wasserstein distance of order `order` between two persistence diagrams of one homology dimension, each a flat `[birth, death, …]` array. Essential points (`death = Infinity`) are matched among their own kind by their finite coordinate; differing counts give `Infinity` (as GUDHI and Hera).

Options (`DiagramWassersteinOptions`):

- `order: number` — The Wasserstein order q, finite and ≥ 1. Required: GUDHI defaults to 1, Dionysus and giotto-tda to 2.
- `internalP?: number` — The ground metric `L_p` between points, ≥ 1 or `Infinity`. Default `Infinity` (GUDHI's).

Honesty: `WASM_HONESTY.md` § Implementation facts: **Wasserstein**

##### `diagramBottleneck(D, E)`

```typescript
diagramBottleneck(D: Vec, E: Vec): DiagramMatching
```

The exact bottleneck distance (L∞ ground metric) between two persistence diagrams of one homology dimension, with an optimal matching.

Honesty: `WASM_HONESTY.md` § Implementation facts: **Bottleneck**

### `@topolab/tda-wasm/ladder`

| Export | Kind | What it is |
|---|---|---|
| `cl4Catalogue` | function | The 76 indecomposables (decomposition order) and the 76 courses. |
| `CL4Course` | interface | One of the 76 alternating zigzag courses of `cl4_courses.json`. |
| `CL4Decomposition` | interface | The decomposition of `H_q` of a ladder filtration on CL(n), `n ≤ 4`. |
| `CL4Indecomposable` | interface | One of the 76 indecomposables of CL(4). |
| `clnCatalogue` | function | The indecomposables of CL(n), `n ≤ 4`, in the order of their extensions by zero in `cl4Catalogue` — 3, 11, 29 and 76 of them for n = 1…4. |
| `CLnIndecomposable` | interface | An indecomposable of CL(n), `n ≤ 4`, through its extension by zero into CL(4) (the first `4 − n` columns padded with zero spaces). |
| `connectedPersistenceDiagram` | function | The connected persistence diagram (Definition 4.7) as a `topoLab.cpd.v1` record. |
| `courseRank` | function | The course function (4.1) of `H_q`: the multiplicity of the longest interval in the tour along an alternating zigzag course, labels as `[column, row]` (`F(1) → F(2) ← F(3) → …`). |
| `CpdCouplingV1` | interface | A coupling of `topoLab.cpd.v1`, endpoints by coordinate. |
| `CpdPointV1` | interface | A point of `topoLab.cpd.v1`: `(birth, death)` with death EXCLUSIVE. |
| `CpdRecordMeta` | interface | What a record says about its data; everything else is filled in. |
| `CpdRecordV1` | interface | The `topoLab.cpd.v1` record: the connected persistence diagram as the TDA Explorer reads it (docs/LADDER.md). |
| `decomposeCL4` | function | The exact indecomposable decomposition of `H_q` over GF(p) of a ladder filtration on CL(n), `n ≤ 4`: 76 zigzag persistence computations (one per course), then `d = A⁻¹ r` solved exactly. |
| `FlatLadderFiltration` | interface | A ladder filtration in the flat form the engine takes and returns. |
| `flattenLadderFiltration` | function | The flat form of a filtration (no copy when it already is flat). |
| `intervalApproximation` | function | The source-sink interval approximation of `H_q` of a ladder filtration, from `n(n+1)/2` zigzag persistence computations. |
| `IntervalApproximation` | interface | The source-sink interval approximation of `H_q` (arrays in interval order). |
| `intervalName` | function | `[b,d]_1`, `[b,d]_2` or `[b2,d2]_2 ⊔ [b1,d1]_1`. |
| `isLoaded` | function | Whether the engine is loaded (a `load` has resolved and no `unload` followed). |
| `LadderFiltration` | interface | A ladder filtration on CL(n). |
| `LadderInterval` | interface | An interval of CL(n), (4.2): a run `[birth, last]` in the upper row, the lower row, or both with `upper.birth ≤ lower.birth ≤ upper.last ≤ lower.last`. |
| `LadderOptions` | interface | Homology dimension and coefficient field. |
| `load` | function | Load the engine. |
| `LoadSource` | type | Where `load` reads a module from: a URL or request, a fetch `Response` (or a promise of one), the bytes, or a compiled `WebAssembly.Module`. |
| `PointCloud` | interface | A point cloud: `n` points of `d` coordinates, row-major (`coords[i·d + c]`). |
| `ripsThinningLadder` | function | The thinning model (arXiv:2310.03649 §5.2) with Vietoris–Rips complexes: the upper row is the Rips filtration of the cloud, the lower row the Rips filtration of the points kept, both at the given edge lengths. |
| `RipsThinningOptions` | interface | Options of `ripsThinningLadder`. |
| `unload` | function | Drop the engine, so that its memory can be reclaimed. |
| `version` | function | The version of the loaded engine (equal to the package's). |

#### Loading (`@topolab/tda-wasm/ladder`)

A WebAssembly module of its own (`@topolab/tda-wasm/ladder.wasm`), loaded apart from the root's.

##### `load(source?)`

```typescript
load(source?: LoadSource): Promise<void>
```

Load the engine. Without `source` it is read from `ladder.wasm` next to the package's code (`@topolab/tda-wasm/ladder.wasm`): from the file in Node, by `fetch` in a browser, where bundlers that understand `new URL(…, import.meta.url)` resolve it. Nothing is written to `globalThis`.

Calling `load` again while a load is in progress or done returns the same promise and ignores `source`; a failed load is not kept, so a later call can retry with a corrected source.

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

#### Ladder filtrations (`@topolab/tda-wasm/ladder`)

##### `ripsThinningLadder(cloud, opts)`

```typescript
ripsThinningLadder(cloud: PointCloud, opts: RipsThinningOptions): FlatLadderFiltration
```

The thinning model (arXiv:2310.03649 §5.2) with Vietoris–Rips complexes: the upper row is the Rips filtration of the cloud, the lower row the Rips filtration of the points kept, both at the given edge lengths. Rips of a subset is the full subcomplex of Rips of the whole cloud, so the rows nest.

Options (`RipsThinningOptions`):

- `keep: ArrayLike<number | boolean>` — Whether each point survives the thinning (is in the lower row's cloud), one entry per point. Required.
- `edgeLengths: ArrayLike<number>` — The edge lengths `ℓ_1 < … < ℓ_n`, strictly increasing: a simplex enters at the first `ℓ_i` at least its diameter (its longest edge). Required.
- `maxSimplexDim?: number` — The largest simplex dimension built (H_q needs q + 1), an integer from 0 to 8. Default 2.

##### `flattenLadderFiltration(f)`

```typescript
flattenLadderFiltration(f: LadderFiltration): FlatLadderFiltration
```

The flat form of a filtration (no copy when it already is flat).

##### `intervalApproximation(f, opts)`

```typescript
intervalApproximation(f: LadderFiltration, opts: LadderOptions): IntervalApproximation
```

The source-sink interval approximation of `H_q` of a ladder filtration, from `n(n+1)/2` zigzag persistence computations.

Options (`LadderOptions`):

- `dim: number` — The homology dimension q, a non-negative integer. Required.
- `coeff?: number` — The prime p of the coefficient field GF(p), from 2 to `2^31 − 1`. Default 2.

##### `connectedPersistenceDiagram(a, meta)`

```typescript
connectedPersistenceDiagram(a: IntervalApproximation, meta: CpdRecordMeta): CpdRecordV1
```

The connected persistence diagram (Definition 4.7) as a `topoLab.cpd.v1` record. Points carry EXCLUSIVE deaths: the interval `[b, d]` of a row is the point `(b, d + 1)`, and a two-row interval `[b2,d2]_2 ⊔ [b1,d1]_1` is the coupling from `(b2, d2 + 1)` to `(b1, d1 + 1)`. Zero multiplicities are omitted; couplings may be negative.

##### `intervalName(iv)`

```typescript
intervalName(iv: LadderInterval): string
```

`[b,d]_1`, `[b,d]_2` or `[b2,d2]_2 ⊔ [b1,d1]_1`.

##### `decomposeCL4(f, opts)`

```typescript
decomposeCL4(f: LadderFiltration, opts: LadderOptions): CL4Decomposition
```

The exact indecomposable decomposition of `H_q` over GF(p) of a ladder filtration on CL(n), `n ≤ 4`: 76 zigzag persistence computations (one per course), then `d = A⁻¹ r` solved exactly. For `n < 4` the filtration is extended by zero into CL(4) — every entry column shifted by `4 − n`, so the first `4 − n` columns are empty — and the summands are mapped back to CL(n) by dropping those columns. The embedding is exact: extension by zero is fully faithful, so it preserves indecomposability and multiplicities, and the engine checks that no summand meets the padded columns. The engine refuses (throws) rather than return a non-integral or negative multiplicity.

Options (`LadderOptions`):

- `dim: number` — The homology dimension q, a non-negative integer. Required.
- `coeff?: number` — The prime p of the coefficient field GF(p), from 2 to `2^31 − 1`. Default 2.

##### `courseRank(f, labels, opts)`

```typescript
courseRank(f: LadderFiltration, labels: readonly (readonly [number, number])[], opts: LadderOptions): number
```

The course function (4.1) of `H_q`: the multiplicity of the longest interval in the tour along an alternating zigzag course, labels as `[column, row]` (`F(1) → F(2) ← F(3) → …`). One zigzag computation.

Options (`LadderOptions`):

- `dim: number` — The homology dimension q, a non-negative integer. Required.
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

### `@topolab/tda-wasm/mapper`

| Export | Kind | What it is |
|---|---|---|
| `load` | function | Load the module. |
| `mapper` | function | The Mapper graph of a point cloud as a `topolab.mapper.v1` record (docs/MAPPER_RECORD.md): the nerve (1-skeleton) of the clustered pull-back of a one-dimensional interval cover of a scalar lens. |
| `MAPPER_SCHEMA_ID` | constant | Types for the Mapper instrument: the `topolab.mapper.v1` record (output) and the options `mapper` accepts (input). |
| `MapperCluster` | interface |  |
| `MapperClusterOptions` | type |  |
| `MapperCoordinateFilter` | interface | Lens: one ambient coordinate, `f(x) = x[axis]`. |
| `MapperCover` | interface |  |
| `MapperCoverOptions` | interface | One-dimensional cubical cover of the lens range. |
| `MapperCoverSet` | interface |  |
| `MapperEdge` | interface |  |
| `MapperFilterOptions` | type |  |
| `MapperLens` | interface |  |
| `MapperNerveSummary` | interface |  |
| `MapperNode` | interface |  |
| `MapperOptions` | interface |  |
| `MapperProvenance` | interface |  |
| `MapperProvenanceOptions` | interface | Provenance fields the engine cannot know by itself. |
| `MapperRecordV1` | interface | Canonical Mapper instrument record. |
| `MapperSchemaId` | type |  |
| `MapperThresholdComponentsCluster` | interface | Connected components of the epsilon-neighbourhood graph on each pull-back (equivalently single linkage cut at epsilon). |
| `MapperUserFilter` | interface | Lens: caller-supplied per-point values (any scalar channel). |
| `PointCloud` | interface | A point cloud: `n` points of `d` coordinates, row-major (`coords[i·d + c]`). |

#### Mapper (`@topolab/tda-wasm/mapper`)

Computed by the module (the Rust core): `await load()` first; `load` is the package root's, re-exported.

##### `load(source?)`

```typescript
load(source?: LoadSource): Promise<void>
```

Load the module. Without `source` it is read from `tda.wasm` next to the package's code (`@topolab/tda-wasm/tda.wasm`): from the file in Node, by `fetch` in a browser, where bundlers that understand `new URL(…, import.meta.url)` resolve it. Nothing is written to `globalThis`.

Calling `load` again while a load is in progress or done returns the same promise and ignores `source`; a failed load is not kept, so a later call can retry with a corrected source.

##### `mapper(points, options)`

```typescript
mapper(points: PointCloud, options: MapperOptions): MapperRecordV1
```

The Mapper graph of a point cloud as a `topolab.mapper.v1` record (docs/MAPPER_RECORD.md): the nerve (1-skeleton) of the clustered pull-back of a one-dimensional interval cover of a scalar lens. Computed by the Rust core, so the module must be loaded first (`await load()`, exported from this entry point and from the package root).

Options (`MapperOptions`):

- `filter: MapperFilterOptions`
- `cover: MapperCoverOptions`
- `cluster: MapperThresholdComponentsCluster`
- `provenance?: MapperProvenanceOptions`

### `@topolab/tda-wasm/experimental`

| Export | Kind | What it is |
|---|---|---|
| `prepareComplex` | function | **Experimental.** Validate, copy and prepare `complex` once, for repeated persistence queries (other fields, other `minPersistence` cutoffs). |
| `PreparedComplex` | interface | A complex validated, copied and prepared once by `prepareComplex` (canonical simplex order and boundary indices held in the module's memory), answering `PreparedComplex.persistence` without repeating that work. |

#### Prepared complexes (`@topolab/tda-wasm/experimental`)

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
  memory), which replaces its instance. Undisposed handles stay alive until `unload()`, so dispose
  each one explicitly.
- Native allocations are freed on disposal, but the wasm linear memory
  does not shrink: its high-water mark stays until the module is unloaded
  and collected.

The ordinary `persistence(complex)` stays stateless; nothing here caches a caller's object or a result.

<!-- END GENERATED API REFERENCE -->

## Development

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
npm run docs:api                                                # regenerate this README's API Reference
npm run docs:api:check # fail when the API Reference is stale
npm run prepare:release                                         # build and pack dist/ and the notices into tda-wasm-dist.tar.gz
```

`scripts/sync-ot-diagram.mjs --check` verifies that the files of
`rust/ot-diagram` are the ot-core files `rust/ot-diagram/UPSTREAM.json`
records, by SHA-256; `--compare` compares them with an ot-wasm checkout and
`--from` copies a newer ot-core.

### Build configuration

`npm run build:wasm` (`scripts/build_wasm.sh`) has one mode: Cargo's release
profile (`rust/Cargo.toml`: `opt-level = 3`, fat LTO, one codegen unit,
`panic = "abort"`) with WASM SIMD, then `wasm-opt -O3`, then
`scripts/f64_lane_reads.mjs`, which rewrites each `f64x2.extract_lane k`
into `i64x2.extract_lane k; f64.reinterpret_i64` (the same bits; V8 then
reads the lane through a general-purpose register, which Rosetta for Linux
executes correctly; see "Browser support"). A Rust panic is a
trap; `call()` in `src/load.ts` then drops the instance and throws an
`Error`, and the next `load()` instantiates the module afresh. The engines
are written not to panic on any input (the raw edge corpora,
`test/raw_*.test.mjs`, check that none traps).

## Demos

### 1. Python demo (native GUDHI)

**File:** `demos/python_alpha_demo.py`

```bash
pip install -r demos/requirements.txt
python3 demos/python_alpha_demo.py
```

### 2. Filtration animation

**File:** `demos/filtration_animation_demo.html`

An animation of an alpha complex built value by value.

```bash
python3 -m http.server 8000
# Open: http://localhost:8000/demos/filtration_animation_demo.html
```

### 3. WebAssembly demo

**File:** `demos/wasm_demo.html`

The weighted alpha complex computed in the browser.

```bash
python3 -m http.server 8000
# Open: http://localhost:8000/demos/wasm_demo.html
```

`alpha-complex-demo/` is a React app (Vite) that depends on the package
(`"@topolab/tda-wasm": "file:.."`) and loads it with `load()`;
`examples/node/example.mjs` is the Node version and `examples/ladder/` builds
connected persistence diagrams end to end.

## Testing

```bash
npm test                                                        # every suite, after the ot-diagram copy check

node scripts/run_test_files.mjs test/cech.test.mjs              # Čech complex
node scripts/run_test_files.mjs test/delaunay_cech.test.mjs     # Čech persistence on the Delaunay–Čech complex
npm run test:ellipsoid                                          # Rips-type ellipsoid complex
npm run test:ellipsoid-cech                                     # ellipsoidal Čech complex (true nerve)
node scripts/run_test_files.mjs test/wing.test.mjs              # 2D wing complex (flag / Rips-type)
node scripts/run_test_files.mjs test/box.test.mjs               # box filtration (nerve, step-quantized)
node scripts/run_test_files.mjs test/kfold.test.mjs             # k-fold cover complex
node scripts/run_test_files.mjs test/witness.test.mjs           # Euclidean witness complex
node scripts/run_test_files.mjs test/distance.test.mjs          # diagram distances
node scripts/run_test_files.mjs test/representations.test.mjs   # landscapes, images, Betti curves
node scripts/run_test_files.mjs test/readme_examples.test.mjs   # every js example of this README, as written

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

- **4 GiB declared maximum and host-refusal diagnostics (2026-10-19):**
  `dist/tda.wasm` is 1,563,692 bytes (gzip -9 576,012), and the ladder is
  189,818 bytes. Rust 1.98.1, wasm-bindgen 0.2.128, Binaryen 132; defaults,
  release mode. The memory declaration and metadata change does not change
  binary length. Native Rust sources, manifests and lockfiles are unchanged.

- **Exact lifted heights and smallest-ball accuracy combined (2026-10-17):**
  `dist/tda.wasm` is 1,489,455 bytes after rebasing the exact triangulations
  and opt-in `flatTolerance` onto the smallest-ball accuracy changes.

- **The smallest-ball accuracy contract (2026-10-17):** `dist/tda.wasm` is
  1,438,014 bytes (gzip -9 536,107; brotli -q 11 411,917), 121,979 more
  than the build of d95f2220 (1,316,035; gzip -9 492,560; brotli -q 11
  379,883): the Čech family's circumscribed balls by minors in three tiers
  (double unrolled per dimension 2 to 4, with one step of refinement;
  double-double; exact integers), the exact containment tests (in double,
  in 768-bit stack integers, in exact integers) and the full Čech rule per
  dimension 1 to 4 (CHANGELOG, 2026-10-17; the refinement added 14,401
  bytes). The glue is unchanged.
- **The filtration accuracy contract (2026-10-17):** `dist/tda.wasm` is
  1,316,035 bytes (gzip -9 492,560; brotli -q 11 379,883), 71,670 more
  than the same build of 54c731cd (1,244,365; gzip -9 463,556; brotli -q 11
  357,837), most of it the power sphere's double-double and exact integer
  tiers, the exact Gabriel tests of the alpha sweep and the removal of
  simplices outside the alpha complex (CHANGELOG, 2026-10-17). The glue is unchanged.
- **The wasm-bindgen module (2026-10-16, release mode, wasm-opt -O3
  --low-memory-unused):** `dist/tda.wasm` is 1,244,000 bytes (gzip -9
  463,570; brotli -q 11 357,611), its glue `dist/pkg/tda_wasm.js` 37,870
  bytes (gzip -9 4,674). Main at `3eebd59f` was 1,250,348 bytes (gzip -9
  465,185; brotli -q 11 359,220); the fixes for the engine-heavy cases
  that were slower than in the Emscripten module (CHANGELOG, 2026-10-16)
  took 6,348 bytes off (`--low-memory-unused` alone saved 9,370; the code
  changes add the rest back). At the switch the module was 1,253,156 bytes (gzip -9
  465,360; brotli -q 11 359,194) with a 37,770-byte glue (gzip -9 4,644).
  The Emscripten module it replaced, built from the same tree just before
  (`feat/bindgen-full-parity`), was 1,351,223 bytes (gzip -9 511,331;
  brotli -q 11 392,763) with a 99,519-byte glue (tda.mjs, gzip -9
  25,435): 98,067 fewer bytes in the module at the switch (107,223 now;
  gzip -9 45,971 fewer then) and 61,749 fewer in the glue. Same engines; gone are the C++ glue, libc++,
  Embind and Emscripten's runtime. Rust 1.98.1, wasm-bindgen 0.2.128,
  binaryen 132. Initial memory 18 pages (1.1 MiB) against 259 (16.2 MiB);
  both declared a 2 GiB maximum at that switch. Current Rust main and ladder
  modules declare 4 GiB since 2026-10-19.

The entries below are the Emscripten module's history.

- **With the ellipsoidal Čech complex in Rust too (built 2026-10-16,
  release mode):** `dist/tda.wasm` is 1,365,373 bytes (gzip -9 518,309;
  brotli -q 11 396,201), against main `af544258` (1,380,096, measured by
  `scripts/ci-local.sh` on that commit): 14,723 fewer bytes. No ellipsoid
  C++ is compiled into the module any more; its Čech builder runs on the
  shared nerve enumerator of the Čech/witness port. Measured before the
  rebase, against the ellipsoid port on main `71407982` (1,695,130), it was
  14,153 fewer. Emscripten 4.0.15 and Rust 1.98.1.
- **With the ellipsoids in Rust (built 2026-10-16, release mode):**
  `dist/tda.wasm` is 1,380,096 bytes against main `c51ae5b1` (1,344,375,
  measured by `scripts/ci-local.sh` on that commit): 35,721 more bytes, the
  ellipsoids and the Rips-type ellipsoid complex in Rust. The C++
  ellipsoid header is still compiled in for the ellipsoidal Čech builder
  until that builder's port. Measured before the rebase onto main without
  Geogram, against main `71407982` (1,659,990 bytes), the box filtration
  in Rust was 608 bytes smaller and the ellipsoids added 35,140; on main
  `ba12c998` the dimension-specialised kernels accounted for 6,786 of the
  ellipsoid port's bytes. Emscripten 4.0.15 and Rust 1.98.1.
- **Without Geogram (built 2026-10-16, release mode):** `dist/tda.wasm` is
  1,342,835 bytes (gzip -9: 506,386), against main `ba12c998` (1,657,253
  bytes; gzip -9 608,339): 314,418 fewer bytes, gzip -9 101,953 fewer. The
  regular triangulations and the k-fold cover's exact signs are Rust
  (`rust/tda-core/src/triangulation`); the Geogram PSM is no longer compiled
  (with it went its logger, command line and stream code). Emscripten 4.0.15
  and Rust 1.98.1 for both builds.
- **With the weighted alpha and Delaunay–Čech builders in Rust (built
  2026-10-16 on main 16a43eb0, release mode, on the Rust triangulations and the Rust Čech and
  witness geometry):** `dist/tda.wasm` is 1,331,942 bytes (gzip -9: 504,530),
  against 1,357,114 (gzip -9 509,189) for the same tree with the C++
  builders: 25,172 fewer bytes, gzip -9 4,659 fewer. Emscripten 4.0.15 and
  Rust 1.98.1 for both builds. The two C++ builders are no longer compiled
  into the module; they stayed as oracles in test/native (on the branch
  `archive/cpp` since 2026-10-16).
- **With the Čech and witness geometry in Rust (built 2026-10-15, release
  mode):** `dist/tda.wasm` is 1,654,556 bytes (gzip -9: 605,010; brotli -q
  11: 455,107), against main `ab2fdddf` (1,623,575; gzip -9 595,463; brotli
  -q 11 447,233): 30,981 more bytes, gzip -9 9,547 more, brotli -q 11 7,874
  more. Same toolchain (Emscripten 4.0.15, Rust 1.98.1). The six C++
  headers it replaced are no longer compiled into the module; they stayed in
  test/native as oracles (on the branch `archive/cpp` since 2026-10-16).
- **With the Rust zigzag engine (built 2026-10-12, release mode):**
  `dist/tda.wasm` is 1,591,627 bytes (gzip -9: 584,408; brotli -q 11:
  439,223), against main `333ecb76` below: 25,159 fewer bytes, gzip -9
  5,003 fewer, brotli -q 11 2,220 fewer. Emscripten 4.0.15 and Rust 1.98.1,
  the same toolchain for both rebuilt versions. The C++ reducer and zigzag
  engine are no longer compiled into the module; they stayed in test/native
  as oracles (on the branch `archive/cpp` since 2026-10-16). The ladder engine's code is unchanged.
- **With the Rust persistence reducer (built 2026-10-11, release mode):**
  `dist/tda.wasm` is 1,616,786 bytes (gzip -9: 589,411; brotli -q 11:
  441,443), 25,385 more than the 0.3.0 build below (gzip -9: +16,743;
  brotli -q 11: +13,873): the Rust reducer, generic over the coefficient
  field and over the three kinds of complex it reads, is added while the
  C++ reducer stays for zigzag. Same toolchain; the ladder engine is
  unchanged.
- **0.3.0 (built 2026-10-11, release mode):** `dist/tda.wasm` is
  1,591,401 bytes (gzip -9: 572,668; brotli -q 11: 427,570) with Emscripten
  4.0.15 and Rust 1.98.1; the ladder engine `dist/ladder/tda_ladder_bg.wasm`
  is 179,426 bytes. The 0.2 module with the planar coupled alpha builder
  and without Geogram's node.js mount block (2026-10-10, same toolchain) was
  1,616,065 bytes; 0.3 removed the complex handles, the
  greedy Wasserstein approximation, the Rips and Delaunay–Čech pipelines and
  the embind-vector entry points, and copied in ot-wasm's diagram distances.
- **Earlier builds:** the build without GUDHI measured 1,577,501 bytes
  (2026-10-05; gzip -9: 563,065; brotli -q 11: 420,366), and with the landscape
  kernel and the size-specialized ball and power-sphere code 1,596,231 bytes.
  The build it replaced, with GUDHI's simplex tree, persistent cohomology,
  bitmap cubical complex and zigzag compiled in (integrate/engine-2026-10 at
  f99fed34, same toolchain), was 1,699,409 bytes (gzip -9: 609,918; brotli
  -q 11: 447,471). The planar coupled alpha builder added 19,893 bytes; its
  `long double` arithmetic is binary128 in software in WebAssembly. Removing
  Geogram's node.js mount block (2026-10-10, issue #21) took 59 bytes off
  the module (1,616,065 bytes) and 758 off its glue. On
  2026-10-01 (1,288,039 bytes), 71,036 bytes were the C++ exception-message
  helpers, without which every C++ error reaches JavaScript with no message.
- Contains the Rust crates (`rust/tda-core`, `rust/ot-diagram`,
  `rust/musl-math`, through `rust/tda-wasm`) and wasm-bindgen's runtime; no
  C++ since 2026-10-16, no Geogram code since 2026-10-15. No GUDHI, Boost,
  Eigen or CGAL code; `THIRD_PARTY_LICENSES.md` lists the code derived from
  GUDHI, CGAL, LEMON and musl.
- Built with `opt-level = 3`, fat LTO, WASM SIMD (`+simd128`) and the
  wasm32 features Rust 1.98 enables by default (bulk memory, sign
  extension, non-trapping float-to-int, multivalue, reference types);
  memory growth to 4 GiB (hosts may refuse earlier).

### Performance

The timings below were taken on 0.2 builds, on the dates given, through 0.2's
API, except the first paragraph. Where the engine a 0.2 call ran is the one a
0.3 function runs, the 0.3 name is given; 0.2's complex handles, Rips
pipeline and Betti entry points have no 0.3 counterpart and keep their 0.2
names.

**Every size, on 0.3 (2026-10-11).** The size sweep below, re-run through the
0.3 API on `main` at 333ecb76 (persistence by the Rust reducer), with the same
inputs and protocol (`results/sweep-2026-10-11.json`, rendered in
[`SWEEP.md`](benchmarks/python_comparison/SWEEP.md)): faster in all 414
like-for-like comparisons, none within 10%, median ×6.4. The smallest ratios
are `bettiNumbers` on the smallest complexes (×1.14 on 219 simplices, ×1.20
on 1,390; it computes the diagram, then reads it), 3D `cubicalPersistence`
against tcripser at 4^3 (×1.23) and `persistence(ripsComplex(...))` at 10
points (×1.39). The `zigzagPersistence` rows were measured again on 2026-10-12
on `main` at 859c62bb (the Rust zigzag engine) and merged into the same file
(`run_bench.py --merge-into`; SWEEP.md names each row's build): ×2.37 to ×435
with values and ×2.76 to ×455 on operation indices against Dionysus 2 (×2.21
to ×327 and ×2.88 to ×335 on the C++ engine), ours taking 0.65 to 1.03 times
as long as on the C++ engine. Against the 0.2 run of 2026-10-05, ours took 1.0
to 1.7 times as long for `zigzagPersistence` (1.4 to 1.9 on the C++ engine of
0.3), 1.3 to 2.0 times for `persistenceLandscape`
(it computes every layer up to `layers`, here 2, where 0.2 computed the one
asked for; GUDHI's counterpart computes both), 1.2 to 1.3 times for
`bettiNumbers` (0.2 reduced only the subcomplex at the value) and 1.5 to 2.0
times for the complex and its diagram (two calls where 0.2 had one), and 0.3
to 1.0 times for
`persistenceImage` and 0.6 to 0.9 times for `diagramWasserstein` above 30
pairs; `persistence` on the Rust reducer took 0.94 to 1.05 times as long as
on the C++ one.

**Every size (2026-10-05).** The size sweep
([`benchmarks/python_comparison/SWEEP.md`](benchmarks/python_comparison/SWEEP.md))
runs every function that has a Python counterpart at 6 to 9 sizes, from tiny
inputs (10 points, 10 pairs, 8x8 images, 27 zigzag operations), where the fixed
cost of a call decides, to the L inputs or beyond, with the same inputs and
protocol (calls under 25 ms timed in batches on both sides). On the build
without GUDHI it found 26 of 676 like-for-like comparisons slower, all on small
inputs: below crossovers (interpolated) of 15 to 61 points for the weighted
alpha builders and 41 to 84 for the Delaunay–Čech builders, with 0.2's Čech
handle and `computeCechPipeline` (`cechPersistence`). After rewriting the
landscape kernel (`persistenceLandscape` calls it once per layer) and removing
the builders' fixed costs (same outputs, bit for bit), the 0.2 build was faster
in all 676, the smallest ratios being 0.2's Čech and Delaunay–Čech complex
handles at 10 points (x1.14, x1.16 against GUDHI's
`DelaunayCechComplex(...).create_simplex_tree`), the Rips handle at 2,000
points (x1.26) and the alpha handle, `computeBettiNumbers` and 3D cubical
persistence on the smallest inputs (x1.29). In the S/L runs
([`RESULTS.md`](benchmarks/python_comparison/RESULTS.md), run
`sweep-and-landscape`): 172 of 172 like-for-like comparisons faster, the
landscape x2.11 at S and x41.9 at L, the smallest ratio the Rips handle at 200
points (x1.18).

**Without GUDHI (2026-10-05).** The build without GUDHI against its Python
counterparts (run `no-gudhi` of
[`benchmarks/python_comparison`](benchmarks/python_comparison/README.md),
`results/no-gudhi.json`, whose ratios RESULTS.md shows beside run
`sweep-and-landscape`; every public function that has one, same inputs and
protocol as the run before): of 172 like-for-like comparisons, it was faster
in 171 and slower in 1 (`computePersistenceLandscape` at 200 pairs, x0.86; that
code did not change then, and the build before, timed in the same session, is
as slow there; it was rewritten since, paragraph above). The run before
(`integrated`) had 170 faster, 2 slower and 4 within 10%; its two losses,
0.2's `buildCechComplexHandle` and `buildDelaunayCechComplexHandle` at 200
points against GUDHI's `DelaunayCechComplex(...).create_simplex_tree` (x0.78,
x0.81), are x1.28 and x1.27 in that run. The functions that harness cannot
time, before against after in one process
([`benchmarks/no_gudhi/RESULTS.md`](benchmarks/no_gudhi/RESULTS.md): the
ellipsoid, wing and box builders, cubical grids of 1, 4 and 5 axes, the 4D Čech
complex, the raw pair exports): 37 cases, none slower by more than 10%, outputs
equal; zigzag persistence 3.5x to 16.6x faster than GUDHI's engine on 19
filtrations ([`docs/ZIGZAG_BACKEND.md`](docs/ZIGZAG_BACKEND.md) §6).

**Against native packages (2026-08-28).** Measured against GUDHI 3.12.0
(Python/C++) and ripser.py 0.6.15, with all three run back to back in one
session on the same machine (Apple M2 Ultra, macOS 26.5.2, Node v24.4.0) on
bit-identical datasets, 2 warmups + median of 5 runs. Full tables,
methodology and caveats:
[`benchmarks/RESULTS_COMPARISON.md`](benchmarks/RESULTS_COMPARISON.md).
Ratio = tda-wasm time / native time; **values above 1 mean tda-wasm was
slower**. The persistence, cubical, Betti-curve and Rips rows predate the
2026-10-05 flat API and engine routing, after which those functions were
faster than GUDHI's Python on the same inputs (the table after the next
paragraphs, and the sweeps above).

| Operation | vs native GUDHI |
|---|---:|
| Persistence image (20×20, 500 pairs) | **0.45x (faster)** |
| Persistence landscape (500 pairs; the code before the 2026-10-05 rewrite) | ~1.2x (slower) |
| Alpha complex construction (3D, 500 pts; before the 2026-10-05 alpha rewrite, not re-measured) | ~1.6x (slower) |
| Persistence computation (PH on a Rips 2-skeleton; PH was GUDHI's then) | ~3.3x (slower) |
| Cubical complex + persistence (100×100; GUDHI's then) | ~4.1x (slower) |
| Betti curve (200 pts; GUDHI's persistence then) | ~4.6x (slower) |
| Bottleneck distance (500 pairs; the former C++ solver) | ~6.8x (slower) |
| Rips complex construction (200 pts), a known gap then | ~104x (slower) |

(Ratios at the largest benchmarked size; release build with SIMD, no
assertions, native WASM exceptions.) That table is the state of 2026-08-28; the
sweeps above supersede it for every function they cover. The persistence,
cubical, Betti-curve and bottleneck rows were not re-measured against native
since; in wasm, the routed build ran these functions faster than the build
just before the routing, by 1.1x (Betti curve, persistence of a simplex list)
to 29x (cubical 1024x1024) and 67x (0.2's `computeBottleneckDistance`, 2,000
points a side): before/after timings on the same inputs are in
[`benchmarks/engine_routing/RESULTS.md`](benchmarks/engine_routing/RESULTS.md).
The alpha row predates the 2026-10-05 rewrite of the weighted alpha builder
and its persistence (CHANGELOG, "Weighted alpha: bulk builder and a direct
reducer"), whose entry has the measurements taken since, against GUDHI 3.12
Python on 10,000 and 100,000 points.

The Rips construction ratio in that table was the JS/wasm boundary, not the
engine. At 200 points (complete 2-skeleton, 1,333,500 simplices) GUDHI's
simplex tree took 11 ms to build inside wasm; timed phase by phase, the object
form of 0.2's `computeRipsComplex` took 1,659 ms, 1,374 ms of it converting the
simplices into JavaScript objects (2026-10-04). Since the flat API
(2026-10-05) the complex comes back as typed arrays, and the Rust core builds
the Rips complex, the cubical cells and the order and facets of an explicit
complex without a simplex tree. Against GUDHI 3.12 Python on the same inputs,
median of one run with Python and wasm rounds alternating, both answers
compared ([`benchmarks/flat_api/RESULTS.md`](benchmarks/flat_api/RESULTS.md);
the 2,000-point noisy torus in R^3, edge <= 0.3, simplices up to dimension 3,
2,185,446 simplices; 2026-10-05):

| Operation (0.3 name; 0.2 call) | tda-wasm | GUDHI Python | Ratio |
|---|---:|---:|---:|
| `ripsComplex` (`computeRipsComplex`) | 88.4 ms | 961 ms (`RipsComplex` + `create_simplex_tree` + `list(get_filtration())`) | 10.9x faster |
| `ripsComplex({ distances })` (`computeRipsComplexFromDistanceMatrix`, 2,000 x 2,000) | 99.0 ms | 993 ms | 10.0x faster |
| 0.2's `computeRipsPipeline` (complex + H0-H3; no 0.3 counterpart) | 312 ms | 1,987 ms | 6.4x faster |
| `persistence` (`computePersistence`, that complex as input) | 454 ms | 3,114 ms (`SimplexTree.insert_batch` + `compute_persistence`) | 6.9x faster |
| 0.2's `computeBettiNumbers` (at the median value) | 391 ms | 1,195 ms | 3.1x faster |
| 0.2's `computeBettiCurve` (1,000 grid values) | 456 ms | 5,318 ms (`representations.BettiCurve`) | 11.7x faster |
| `cubicalComplex` (`computeCubicalComplex2D`, 512 x 512 image, all cells) | 22.4 ms | 67.2 ms (`all_cells()`, values in grid order, unsorted) | 3.0x faster |
| `cubicalComplex` (`computeCubicalComplex`, 64^3 volume, all cells) | 36.8 ms | 108 ms | 2.9x faster |

On the smaller inputs (200 points, 59,660 simplices; 64 x 64 and 16^3 grids)
the same calls were 2.1x (Betti numbers) to 9.3x (Betti curve) faster.
Objects cost extra (`materialize()` of the 2,185,446 simplices: 148 ms). Who
needs the diagram and not the complex calls `ripsPersistence`: 10.5 ms for
the 2,000-point cloud above, H0-H2. In 0.3 the Betti numbers and curves are
read off a diagram (`bettiNumbers(persistence(c), t)`; in TypeScript until
2026-10-15, in the Rust core since), so their cost is that of `persistence`
plus the reading.

Wasserstein was left out of the 2026-08-28 table: when it was measured the
WASM path was Hera's auction OT at a 0.01 relative-error tolerance while GUDHI
uses POT's exact OT. Since 2026-10-05 both are exact (CHANGELOG.md has those
timings), and since 0.3 `diagramWasserstein` runs ot-wasm's code, not
re-measured here.

The Rust persistence core (`ripsPersistence` and cubical persistence of 2D
and 3D grids; see [Rust persistence core](#rust-persistence-core)), measured
2026-10-04 on the same inputs with the same parameters, in wasm against native
Python, single-threaded, timing only each library's own call, minimum (median)
milliseconds (the core was then a separate wasm-bindgen module returning a
`Float64Array`; it is the same code, now linked into the main module):

| Case | Rust core (wasm) | Fastest native |
|---|---:|---:|
| Rips, 200 points, no threshold, H0-H1 | 0.76 (0.84) | 4.08 (4.55) GUDHI RipsPersistence |
| Rips, 1000 points, threshold 0.15, H0-H1 | 3.08 (3.21) | 12.42 (14.25) GUDHI RipsPersistence |
| Rips, 500-point sphere, threshold 0.5, H0-H2 | 1.45 (1.53) | 5.31 (5.61) GUDHI RipsPersistence |
| Rips, 800-point circle, no threshold, H0-H1 | 151 (157) | 2,830 (2,976) GUDHI RipsPersistence |
| Cubical 1024x1024, T-construction | 65 (67) | 132 (141) CubicalRipser `tcripser` |
| Cubical 1024x1024, V-construction | 66 (67) | 126 (131) CubicalRipser `cripser` |
| Cubical 64^3 noise, T-construction | 243 (264) | 471 (477) CubicalRipser `tcripser` |

Every row's diagram matches. On these inputs no native library was faster;
the smallest margin is against CubicalRipser on the large cubical inputs,
1.9x by minimum (1024x1024 V-construction and 64^3 noise) and 1.8x by median
(64^3 noise). Protocol, all libraries and notes:
[`benchmarks/rust_core/RESULTS.md`](benchmarks/rust_core/RESULTS.md). On
2026-10-05 (another 1024x1024 image, other load) 0.2's
`computeCubicalPersistence2D` (`cubicalPersistence` of a 2D image) took
75.5 ms and the V-construction 69.8 ms (minimum, `benchmarks/engine_routing/`,
when those calls also built pair objects).

**Commutative ladders against commutazzio (2026-10-10).** `decomposeCL4`
against commutazzio 0.5.2's CL(4) decomposition, with commutazzio installed
without fzzpy, so FZZ is not installed and never runs
([`benchmarks/ladder_decomposition/RESULTS.md`](benchmarks/ladder_decomposition/RESULTS.md)).
All 471 decompositions agree: 115 ladder filtrations with n ≤ 4 over GF(2),
GF(3) and GF(5), and 42 of them also over GF(7), GF(11) and GF(32749). Median
of 5 alternated rounds on one Apple M2 Ultra with other jobs running: at
GF(2), on 4 inputs of 17 to 17,158 simplices, commutazzio's time is 27.0× to
50.4× ours; at GF(32749), on a 508-simplex input, 3,429×.

- **Computation:** everything runs client-side; no server is involved.
- **Browser support:** Chrome 91+, Firefox 89+, Safari 16.4+, Edge 91+, and
  Node 22 or later; CI tests Node 22 and 24 (the module uses WASM SIMD, bulk
  memory and reference types; since 2026-10-16 it no longer needs WASM
  exceptions). Rosetta for Linux (Docker Desktop's linux/amd64 containers on
  Apple silicon) mis-executes two x86-64 patterns V8 emits for f64x2 lane
  reads; the module avoids both since 2026-10-17 (before, 4D Čech values
  came out wrong there), and `npm run test:rosetta` checks it in such a
  container. x86-64 Node on macOS (Rosetta 2 of macOS) was not affected.
  `npm run test:browser` tests the packed package in installed Chrome and Edge,
  Playwright WebKit (not Safari), and Playwright Firefox. Missing Edge, WebKit
  or Firefox prints `SKIP`; Chrome is required. Selecting one browser requires it.
  `npm run test:browser:apple` opens real Safari and Safari in an iOS 27.1 Xcode
  Simulator, tests the same six direct/bundled pages against Node, then shuts down
  and deletes its temporary simulator. This on-demand GUI script uses HTTP
  POST-back results, requires no WebDriver or Safari remote automation, and is
  excluded from local CI. Run `npm run build` first. Both commands require every
  encoded numerical result to match Node exactly; tested versions describe
  coverage, not minimum supported versions.

### Architecture

```
┌──────────────────────────────────────────┐
│   JavaScript / TypeScript application    │
├──────────────────────────────────────────┤
│   TypeScript API (src/*.ts)              │
│   ├── @topolab/tda-wasm: load, checks,   │
│   │   diagrams, Betti numbers            │
│   ├── @topolab/tda-wasm/mapper (TS only) │
│   └── @topolab/tda-wasm/ladder ──────────┼──► ladder.wasm (ladder/, Rust)
├──────────────────────────────────────────┤
│   wasm-bindgen bindings, tda.wasm        │
│   (rust/tda-wasm: checks, results)       │
├──────────────────────────────────────────┤
│   Rust engines                           │
│   ├── tda-core: complexes (Rips, alpha,  │
│   │   Čech, Delaunay–Čech, witness,      │
│   │   k-fold cover, coupled alpha,       │
│   │   ellipsoid, wing, box, cubical),    │
│   │   triangulations, persistence,       │
│   │   zigzag, representatives,           │
│   │   volume-optimal cycles, Mapper,     │
│   │   landscapes, images, Betti curves   │
│   ├── ot-diagram: bottleneck,            │
│   │   Wasserstein (ot-wasm's ot-core)    │
│   └── musl-math: exp, log, pow, hypot    │
└──────────────────────────────────────────┘
```

### Geometry kernel

`rust/tda-core` holds the permissive geometry that used to come from CGAL
(written in C++ first, in src/geom; those headers were the oracles in
test/native until 2026-10-16 and are on the branch `archive/cpp` since,
with their outputs kept as recorded fixtures):
minimal enclosing balls (Welzl), power spheres, weighted alpha filtration
values, the Čech and Delaunay–Čech complexes, farthest-point subsampling, the
weak witness complex, the Rips-type ellipsoid complex, the ellipsoidal Čech
complex (the nerve over the same ellipsoids), a 2D wing complex (flag /
Rips-type, never a nerve), the box filtration (a nerve, by Helly for boxes),
the k-fold cover and the planar coupled alpha complex. The weighted regular
triangulations, in 3D and in the plane, are the Rust core's
(`rust/tda-core/src/triangulation`: exact predicates and Simulation of
Simplicity, Geogram's tie rule in 3D and a consistent one in 2D), and so are the
k-fold cover's exact signs (`exact.rs`). The box filtration touches neither,
being pure interval arithmetic.

Arithmetic is double precision, so the same numerical caveats as the former
`CGAL::Epick_d` build apply to near-degenerate input; exactly degenerate input
(coplanar, collinear, coincident) is routed to explicit lower-rank code paths.
Alpha, Čech, sampling and witness are pinned to fixtures generated from the
old CGAL-backed binary (`rust/tda-core/tests/fixtures/alpha_native/cgal_alpha.tsv`,
`cech_dcech/cpp_oracle.txt`, `geometry_witness/witness_cgal.txt`). The two ellipsoid complexes have
no CGAL-backed predecessor to record: their birth radii come out of iterative
solvers, so bit-exact pinning across compilers is neither achievable nor
meaningful, and they are gated instead on independent verifiers plus
reductions to code that is oracled. The Rips-type one uses a K-function
sign-change verifier plus agreement with two external implementations
(reasoning in `rust/tda-core/tests/fixtures/ellipsoid/gen_ellipsoid_fixture.py`); the Čech one uses an
independent primal verifier applied to every simplex of a real complex, the
source paper's own printed Section 2.4 number, and the isotropic reduction to
the Čech complex. The wing complex and the box filtration have no such oracle
(neither has a reference implementation); they are pinned to independent
oracles, ported from the native C++ tests to Rust in
`rust/tda-core/tests/wing_oracles_from_native.rs` and
`rust/tda-core/tests/box_oracles_from_native.rs` (the wing complex is Rust
since 2026-10-15, checked bit for bit against outputs recorded from the C++
header, `test/fixtures/wing_rust/`).
The box filtration's oracles are an arrangement-vertex enumeration of its
growth objective and an all-subset nerve simulator that never uses the Helly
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
cospherical and cocircular lattices and duplicate points included
([WASM_HONESTY.md](WASM_HONESTY.md), row "Reproducibility").

### Memory

The main and ladder modules declare a **4 GiB** maximum (65,536 wasm pages).
The former 2 GiB maximum was inherited from Emscripten. A declared maximum
is an address-space bound, not a promise that a browser or device can supply it.
Desktop acceptance checks cover installed Chrome/Edge, Playwright Firefox/WebKit
and real macOS Safari. iOS 27.1 Simulator Safari can load the same module and
run small calls. In the million-point 3D alpha check it refuses growth after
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
  wasm memory. Nothing needs to be freed, and the root, `/ladder` and
  `/mapper` entry points return no handles. The one exception is the
  experimental `prepareComplex` (`@topolab/tda-wasm/experimental`), whose
  handle holds a native snapshot until `dispose()` or `unload()`; see
  [Prepared complexes](#prepared-complexes-topolabtda-wasmexperimental-experimental).
- Inside a call, Rust frees what it allocated; every argument is copied in
  and every result copied out, and the TypeScript layer creates nothing to
  delete.
- wasm memory grows on demand and never shrinks; `unload()` drops the module
  so that the whole memory can be reclaimed.

## Project structure

```
tda-wasm/
├── src/
│   ├── index.ts                   # @topolab/tda-wasm: the public entry point
│   ├── load.ts                    # load, unload, isLoaded, version; calls into the module
│   ├── memory.ts # capacity-error interfaces
│   ├── source.ts                  # what load() accepts, compiled to a WebAssembly.Module
│   ├── check.ts                   # argument checks (TypeError, RangeError)
│   ├── types.ts                   # Complex, Diagram, Grid, Scale, …
│   ├── complex.ts                 # the builders and their …Persistence functions
│   ├── persistence.ts             # persistence, Rips, cubical, zigzag, volume-optimal cycles
│   ├── prepared.ts                # prepareComplex, the native snapshot handle
│   ├── diagram.ts                 # Betti numbers, landscapes, images, distances
│   ├── diagram_of.ts              # engine pairs to per-dimension diagrams
│   ├── flat.ts                    # pointCloud, materialize, flatten
│   ├── ladder.ts                  # @topolab/tda-wasm/ladder
│   ├── mapper/                    # @topolab/tda-wasm/mapper (checks and record; graph in rust/)
│   ├── experimental.ts            # @topolab/tda-wasm/experimental (may change in any release)
├── dist/                          # build outputs (not committed)
│   ├── tda.wasm, pkg/tda_wasm.js  # the module and its wasm-bindgen glue
│   ├── ladder/                    # the ladder engine (wasm-bindgen)
│   └── *.js, *.d.ts               # the compiled TypeScript API
├── rust/
│   ├── tda-core/                  # the Rust engines
│   ├── tda-wasm/                  # the module's bindings (wasm-bindgen)
│   ├── ot-diagram/                # ot-wasm's diagram distances, copied verbatim
│   ├── musl-math/                 # musl's exp, log, pow, hypot in Rust
│   └── musl-math-oracle/          # musl-math against recorded results of Emscripten's musl
├── ladder/                        # the commutative-ladder engine (Rust → ladder.wasm)
├── test/                          # node:test suites and the recorded fixtures
├── benchmarks/                    # timings and comparisons
├── demos/, examples/              # demos and usage examples
├── alpha-complex-demo/            # React demo app
├── scripts/                       # build scripts, generators, checks
└── docs/                          # design notes, migration, references
```

## Contributing

See [CONTRIBUTING.md](CONTRIBUTING.md) for the build and test commands and the
oracle and fixture rules. Report security issues as described in
[SECURITY.md](SECURITY.md), not in public issues.

## References and citation

- [GUDHI Library](https://gudhi.inria.fr/): the reference C++/Python TDA library; a test oracle here
- [wasm-bindgen](https://github.com/wasm-bindgen/wasm-bindgen): Rust to JavaScript bindings for WebAssembly
- [Geogram](https://github.com/BrunoLevy/geogram): the regular triangulations follow its conventions (its Delaunay PSM was vendored until 2026-10-15)
- [Persistent homology](https://en.wikipedia.org/wiki/Persistent_homology): background

For full provenance (the papers behind each algorithm of the Rust core and
of the C++ it replaced, the licenses and canonical citations of Geogram and of Hera and
Ripser (vendored until 2026-10-05), and the oracles used only in tests, GUDHI
among them) see [docs/REFERENCES.md](docs/REFERENCES.md). To cite this
software itself, use [CITATION.cff](CITATION.cff) (also readable via GitHub's
"Cite this repository" button). Citations for the original research this
package implements belong to the papers listed there, not to this package.

## License

**MIT**: see the LICENSE file.

Earlier releases (v0.1.x) were GPL-3.0-or-later because the binary statically
linked CGAL's GPL dD Triangulations package. CGAL has been replaced: the
weighted triangulation came from the BSD-licensed Geogram Delaunay PSM until
2026-10-15 and is now this package's Rust code (following Geogram's
conventions, under its BSD-3 notice), and the remaining geometry (min enclosing balls, alpha filtration values,
Čech complex, 2D wing complex, farthest-point subsampling and the weak
witness complex) is MIT code in `rust/tda-core` (Rust; the C++ it was
first written in (src/geom) was kept as test oracles in test/native until
2026-10-16 and is on the branch `archive/cpp` since). No CGAL header is included or
compiled. Since 2026-10-05 no GUDHI header is either: the simplex tree,
persistent cohomology, bitmap cubical complex and zigzag persistence GUDHI
provided are replaced by this package's Rust core. Of the pieces once
transcribed from GUDHI, the weak witness enumeration and the dimension-0
union-find are rewritten from their definitions and the cubical lower-star
propagation is gone; farthest-point sampling (`rust/tda-core/src/geometry/sampling.rs`) is
still an edited port of GUDHI 3.11.0's `choose_n_farthest_points` (MIT,
Copyright (C) 2016 Inria; the notice is in the file), and the enclosing-ball
value rule of the Čech builders is GUDHI's `MEB_filtration.h` rule implemented
on this package's own code. The diagram distances (`rust/ot-diagram`) are
ot-wasm's MIT code, whose network simplex pivot (`rust/ot-diagram/src/emd.rs`)
is derived from LEMON 1.3.1 (Boost Software License 1.0). Full attribution
for all bundled libraries is in [THIRD_PARTY_LICENSES.md](THIRD_PARTY_LICENSES.md).

Collinear alpha inputs use exact integer hull predicates outside the safe
expansion range, including extreme finite coordinate scales.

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

## Input size limits

These are measured largest successful calls, not guaranteed limits. the 2026-10-19 4 GiB check reruns the 2026-10-17 capacity benchmark memory-limited rows on the 4 GiB default in Node v24.4.0, Chrome for Testing and Playwright WebKit on Apple M2 Ultra, macOS arm64. It starts at each previous largest success and doubles to the first stop, with fresh processes and the same inputs, parameters, 60 second call / 300 second setup budgets. One lane per runtime may run concurrently. Three one-minute load readings below 18 gate each attempt; a load of 18 or higher during the attempt discards it. Rips cocycles, diagram bottleneck/Wasserstein, and all native columns retain the 2026-10-17 capacity benchmark measurements: their non-memory caps/timeouts or native build did not change. Cubical size is side length; diagram-distance size is pairs per diagram.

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
| kFoldCoverPersistence, points uniform in the unit cube [0,1]^3, k 2, maxSquaredRadius omitted (Infinity), maxSimplexDim 2, coeff 2 | 65536 | 65536 | 65536 | 131072 |
| cubicalPersistence, construction 'T' (the default), values uniform in [0,1], shape [side, side]. Size is the side length | 8192 | 8192 | 8192 | 16384 |
| cubicalPersistence, construction 'T' (the default), values uniform in [0,1], shape [side, side, side]. Size is the side length | 256 | 256 | 256 | 256 |
| witnessComplex, witnesses uniform in the unit cube [0,1]^3, landmarks = max(4, min(n, round(sqrt(n)))), maxSquaredRelaxation 0.05, maxSimplexDim 1 | 1048576 | 1048576 | 1048576 | 1048576 |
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
| k-fold cover | 131072 timeout at 60 s | 131072 timeout at 60 s | 131072 timeout at 60 s | 262144 timeout at 60000 ms |
| Cubical 2D | 16384 TOO_LARGE | 16384 TOO_LARGE | 16384 TOO_LARGE | 32768 timeout at 60000 ms |
| Cubical 3D | 512 TOO_LARGE | 512 TOO_LARGE | 512 TOO_LARGE | 512 timeout at 60000 ms |
| Witness complex | 2097152 timeout at 60 s | 2097152 timeout at 60 s | 2097152 timeout at 60 s | 2097152 timeout at 60000 ms |
| Zigzag | 8388608 JavaScript heap OOM (process abort) | 8388608 TOO_LARGE | 8388608 TOO_LARGE | ceiling 10000000; returned ok |
| Volume optimal cycles | 2097152 TOO_LARGE during setup | 2097152 TOO_LARGE during setup | 2097152 TOO_LARGE during setup | 4194304 timeout at 60000 ms |
| Diagram bottleneck | 32768 timeout at 60000 ms | 32768 timeout at 60000 ms | 32768 timeout at 60000 ms | 65536 timeout at 60000 ms |
| Diagram Wasserstein | 4096 refusal: `invalid parameter diagramWasserstein cost entries exceed memory budget (16777216)=16785409` | same | same | same |

At 16,777,216 weighted 3D alpha points, all three runtimes refuse with `TOO_LARGE` (the first run of this table recorded an internal `Error` there; the capacity-overflow check described below fixed it). At 8,388,608 zigzag vertices given as caller-built objects, Node exhausts its default JavaScript heap and aborts the process; Chrome and WebKit instead reach a wasm `TOO_LARGE` refusal, and the packed-record form refuses with `TOO_LARGE` in all three. Host termination is outside the instance-recovery contract. Node's witness result at 1,048,576 points took 58.6 seconds; its former stop was a timeout, so that changed measured size is not evidence of a memory-caused speed gain.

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
