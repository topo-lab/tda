# tda-wasm

Topological data analysis in WebAssembly for the browser and Node.js: **selected** algorithms in this package's own C++ (`src/geom`, with the vendored Geogram triangulator) and its Rust persistence core, linked into one module. See the Features table for what is compiled. No GUDHI header is compiled into the module (since 2026-10-05); one source file, `src/geom/sampling.hpp`, is an edited port of GUDHI's farthest-point sampling (MIT, with GUDHI's notice). Otherwise GUDHI, like ripser.py, CubicalRipser, Dionysus and CGAL, is a development-time oracle the tests compare against.

> **Note:** This package is independent of GUDHI, a project of [Inria](https://gudhi.inria.fr/), and is not affiliated with or endorsed by the GUDHI team. The main class keeps its historical name, `GudhiPersistentCohomology`. Licensed **MIT** (see [License](#license)).

## Features

| Feature | Status | Backend | Notes |
|---------|--------|---------|-------|
| **Alpha Complex** | Stable | `src/geom` + Geogram | Weighted/unweighted via Geogram regular (weighted Delaunay) triangulations; GUDHI's filtration algorithm reimplemented without CGAL |
| **Persistent Cohomology** | Stable | Rust core + own reducer | Persistence of any explicit complex given as typed arrays — closed and monotone, validated and put in one documented order by the Rust core, no simplex tree — and of every builder's complex, reduced by our own (co)homology reducer with clearing: GUDHI's diagram, every value bit; coefficient fields up to 46337 |
| **Cubical Complex** | Stable | Rust core + own reducer | Cells of complexes of any dimension (up to 16 axes) from the Rust core: GUDHI's bitmap numbering, values and order, as typed arrays, without building a bitmap (a cell whose smallest top cells carry both -0 and +0 is at -0). Persistence of 2D and 3D grids (T-construction) from the Rust core (union-find with Alexander duality, H1 of volumes over Z/p), other dimensions by our own reducer on the Rust core's cells. Same diagrams as GUDHI's bitmap |
| **Vertex Cubical Persistence** | Experimental | Rust core | 2D V-filtration (values on vertices, lower star) H₀/H₁ by union-find on the primal grid and its planar dual. No 3D |
| **Zigzag Persistence** | Stable | `src/geom` | Insertions and removals supported. One engine, the FastZigzag conversion (Dey–Hou 2022): the zigzag becomes one ordinary filtration of a cone complex, reduced over Z/2 by our persistent cohomology. Input that is not a zigzag of cell complexes (a face missing, a cell inserted twice, a face removed before its coface; in the filtered method, values that are not monotone or are NaN) is refused with a message. Pinned bar for bar against the barcodes GUDHI's `Zigzag_persistence` gave before it was removed, and against Dionysus 2 on 24 sequences with true removals and reinsertions. See `docs/ZIGZAG_BACKEND.md` |
| **Čech Complex** | Stable | `src/geom` | Full Čech complex in any dimension, radii from Welzl minimal enclosing balls. Its persistence (`computeCechPipeline`, `buildCechComplexHandle`) for points in dimension 1 to 3 is computed on the **Delaunay–Čech complex** (`computeDelaunayCechComplex*`): the same diagram (Bauer–Edelsbrunner 2017; checked bit for bit against the full complex) from a far smaller complex: 41,718 simplices instead of 1,994,733 for 2,000 points on a noisy torus at radius 0.15 |
| **Ellipsoid Complex (Rips-type)** | Experimental | `src/geom` | **Flag complex** (Rips-type), not a nerve — which is what the source paper builds and says it builds. Anisotropic ellipsoids from local PCA, per [arXiv:2408.11450](https://arxiv.org/abs/2408.11450). 2D/3D only. The nerve over the same ellipsoids is the separate builder below |
| **Ellipsoidal Čech Complex** | Experimental | `src/geom` | **True nerve (ellipsoidal Čech).** Ellipsoids are convex, so every subfamily intersection is convex, the cover is good at every radius and the nerve lemma applies — this complex is homotopy equivalent to the union of the growing ellipsoids at every scale. Per-simplex minimal intersection radius, per [arXiv:2606.01548](https://arxiv.org/abs/2606.01548). Same ellipsoids as the row above; 2D/3D only |
| **Wing Complex** | Experimental | `src/geom` | 2D **flag complex (Rips-type)**, never a nerve. Implementation in this repository of Weng–Zhao 2026 (doi:10.3934/math.2026034). Analytic pair births. `computeWingGeometry` returns the wings themselves — including the normals the builder estimated — so a renderer never re-estimates them. 3D is open research and is not implemented. |
| **Box Filtration** | Experimental | `src/geom` | 2D/3D **nerve (= flag, by Helly for boxes)** of a cover by grown axis-aligned boxes; step-quantized filtration. Implementation in this repository of [arXiv:2404.05859](https://arxiv.org/abs/2404.05859). Bar endpoints are multiples of the step size π — a resolution you choose, not noise. No LP solver: the paper's growth program is solved in closed form |
| **k-Fold Cover Complex** | Stable | `src/geom` + Geogram | **Exact (order-k Delaunay nerve).** Order-k Delaunay mosaic filtered by the squared radius function; its persistence equals the multicover persistence of `{x : |B(x,r) ∩ X| ≥ k}` exactly (Edelsbrunner–Osang "Almost Nerve" lemma), so no approximation tag applies. 3D, unweighted points only; coincident and exactly cospherical input (unjittered lattices from k = 2 on) is rejected, not degraded. Input cospherical only to within double precision (the Explorer's 100-point sphere at k ≥ 4) is answered by an exact O(n⁵) fallback, at most 128 points, reported as `diagnostics.usedExactFallback` |
| **Coupled Alpha Complex (2D)** | Experimental | `src/geom` | **True nerve** of a planar two-colour cloud (Reani–Bobrowski, [arXiv:2105.08113](https://arxiv.org/abs/2105.08113), Definition 3.1): each point's closed ball cut by its own colour's Voronoi cell, squared-radius values. The colour-0 sub-complex is the survivors' own alpha complex and the whole complex has the homotopy type of the union of all the balls, so one call gives both rows of a survivor-to-original commutative ladder (`tda-wasm/ladder`). A bounded solver written in this repository: at most 24 points, simplices up to dimension 3, floating point with a 1e-12 relative tolerance. See `docs/COUPLED_ALPHA_2D.md` |
| **Euclidean Witness Complex** | Experimental | `src/geom` | *Weak* (relaxed) witness complex only, written from the definitions (de Silva–Carlsson 2004, relaxed as in Boissonnat–Guibas–Oudot 2009): GUDHI `Euclidean_witness_complex` semantics, the same complex wherever the landmarks agree; the strong variant is not wired up. Landmarks via deterministic farthest-point sampling (fixed starting index, an exact tie to the smallest index), not random |
| **Bottleneck Distance** | Stable | Rust core | Exact bottleneck distance between persistence diagrams (augmenting paths over a k-d tree) |
| **Rips Complex** | Experimental | Rust core | `computeRipsComplex*` build the complex in the Rust core by clique enumeration over a sorted neighbour graph (no simplex tree): GUDHI's `Rips_complex` simplices, every value bit, as typed arrays. `computeRipsPersistence*` compute the diagram directly, no complex, with GUDHI's values. `computeRipsPersistenceWithRepresentatives*` (Rust core) return the same pairs plus a representative per bar: a **cycle** (homology, finite bars) or a **cocycle** (cohomology, every bar). See `docs/RIPS_REPRESENTATIVES.md`, WASM_HONESTY.md |
| **Wasserstein Distance** | Experimental | Rust core | **Exact** q-Wasserstein optimal transport (network simplex on the diagonal-augmented transport problem, L-infinity ground metric), up to 2^24 transport arcs (about 4,095 points a side); explicit `*Greedy` fallback remains approximate |
| **Betti Numbers and Curves** | Experimental | Own reducer | One persistence computation per call; a curve is read off the sorted births and deaths at each grid value |
| **Persistence Landscapes** | Experimental | `src/geom` | The k-th landscape sampled at the points you give (not the exact piecewise-linear function): each pair's tent laid on its run of the sorted points, the k largest kept per point (selected in one sweep above k = 16); one typed-array call. The values of the definition, bit for bit |
| **Persistence Images** | Experimental | Manual C++ | Gaussian kernel rendering onto 2D grid |
| **Rips representatives** | Experimental | Rust core | `computeRipsPersistenceWithRepresentatives*` — `{ kind: 'cycles' }` (default): drawable homology cycles for finite pairs; `{ kind: 'cocycles' }`: cohomology cocycles for every pair, as ripser.py's `do_cocycles`. Every representative is checked against the input in `test/rips_representatives.test.mjs`. Not shortest cycles. See `docs/RIPS_REPRESENTATIVES.md` |
| **Volume-optimal cycles** | Experimental | `src/geom` | `computeVolumeOptimalCycle` / merge-tree path: Obayashi 2018 §5 for **(n−1)-homology** on convex triangulations in Rⁿ only. Clean-room (no HomCloud). Not general-q VOC; not HomCloud parity. See `docs/VOLUME_OPTIMAL_CYCLE.md` |
| **Commutative ladders** | Experimental | Rust → wasm (`ladder/`, `tda-wasm/ladder`) | From a ladder filtration (each simplex's entry column in the lower and upper row of CL(n)), over GF(p): the **exact** decomposition of `H_q` on CL(n), n ≤ 4, into indecomposables (on CL(4) its 76: 55 intervals, N1…N21; CL(1)–CL(3) by extension by zero, reported on CL(n)), and on CL(n) the source-sink interval approximation and **connected persistence diagram** as a `topoLab.cpd.v1` record (Hiraoka–Nakashima–Obayashi–Xu, arXiv:2310.03649). Computed by zigzag persistence of subcomplexes only (FastZigzag over GF(p)). Equi-oriented ladders and the ξss assignment only. See `docs/LADDER.md`. |
| **Mapper** | Experimental | Pure TypeScript (`src/mapper/`) | Second instrument, **not** a filtration: `computeMapper` returns the 1-skeleton of the nerve of a clustered pull-back cover as `topolab.mapper.v1`. No persistence, no bars. Not in the wasm; no `initialize()`. Nerve depends on lens/cover/clusterer. See `docs/MAPPER_RECORD.md`, `docs/MAPPER_INSTRUMENT.md` |

## Installation

This package is **not published to npm yet**, and there is no release
archive. Build it from a source checkout as below. The package tarball does
not include the repository's build inputs (`third_party/` and the Rust crates
in `rust/` and `ladder/`), so it is not a source-build route.

### Build from Source

**Prerequisites** (the versions CI uses):
- Emscripten SDK 4.0.15 (`source emsdk_env.sh`)
- Rust 1.98.1 with the `wasm32-unknown-emscripten` and `wasm32-unknown-unknown` targets (`rustup target add wasm32-unknown-emscripten wasm32-unknown-unknown`): the Rust core is linked into the module, and the commutative-ladder engine is its own wasm module
- `wasm-bindgen-cli` 0.2.128 (`cargo install wasm-bindgen-cli --locked --version 0.2.128`) for the ladder engine, and optionally binaryen's `wasm-opt` (without it the ladder module ships unoptimised)
- Node.js 22 or later (CI tests Node 22 and 24)

No GUDHI, Boost, Eigen or CGAL headers are needed, and the build stops if the
preprocessor reaches a `gudhi/` or `boost/` header. Geogram is vendored in
`third_party/geogram_delaunay` and compiled as part of the build. (GUDHI's
Python package and C++ headers are used by some tests and fixture generators
only; see [THIRD_PARTY_LICENSES.md](THIRD_PARTY_LICENSES.md).)

**Build:**

```bash
git clone https://github.com/topo-lab/tda-wasm.git
cd tda-wasm
npm ci
npm run build    # the TypeScript wrapper, the WebAssembly module, the ladder engine
npm test
```

This compiles the C++ and Rust code to WebAssembly (`dist/persistent_cohomology.wasm`, about 1.6 MB; see [WASM Module Size](#wasm-module-size)) and the TypeScript wrapper into `dist/`.

To use the build from another project, pack it and install the tarball there:

```bash
npm pack                                   # in the checkout: tda-wasm-0.2.0.tgz
npm install /path/to/tda-wasm-0.2.0.tgz    # in your project
```

Then `import { GudhiPersistentCohomology, materialize } from 'tda-wasm';`.

## Quick Start

### Basic Example (weighted alpha — `src/geom` + Geogram, stable)

Start here. The Rips builders are still an experimental API, so this stable weighted-alpha path is the recommended first example.

Save it as `quickstart.mjs` in the root of a built checkout and run `node quickstart.mjs`. From another project, import from `'tda-wasm'` instead, after installing the packed tarball (see Installation).

```typescript
import { GudhiPersistentCohomology, materialize } from './dist/persistent_cohomology.js';

const gudhi = new GudhiPersistentCohomology();
await gudhi.initialize();

const points = [
  { x: 1, y: -1, z: -1, weight: 4 },
  { x: -1, y: 1, z: -1, weight: 4 },
  { x: -1, y: -1, z: 1, weight: 4 },
  { x: 1, y: 1, z: 1, weight: 4 },
  { x: 2, y: 2, z: 2, weight: 1 },
];
const complex = gudhi.computeWeightedAlphaComplex(points); // { vertices, offsets, filtrations }
const pairs = gudhi.computePersistence(complex);            // Float64Array [dimension, birth, death] * m

console.log('Persistence pairs:', materialize(pairs));      // [{ dimension, birth, death }, ...]
console.log('Betti numbers:', gudhi.computeBettiNumbers(complex, -2.0)); // Uint32Array

gudhi.dispose();
```

### Results are typed arrays

Every builder returns its complex as three typed arrays, every persistence
method returns its pairs as one `Float64Array`, and the functions that take a
complex take it in the same form. Nothing is converted to JavaScript objects
unless you ask for it.

```typescript
interface FlatSimplices {
  vertices: Int32Array;     // the vertex ids of every simplex, concatenated
  offsets: Uint32Array;     // length n + 1: simplex i is vertices[offsets[i] .. offsets[i + 1])
  filtrations: Float64Array; // the value of simplex i
}
// pairs: Float64Array [dimension, birth, death, dimension, birth, death, ...]
// (death is Infinity for an essential class)
```

- `materialize(complex)` gives the `{ vertices, filtration }[]` list,
  `materialize(pairs)` the `{ dimension, birth, death }[]` list, and
  `materialize()` of a volume-optimal-cycle or Rips-representatives result
  its objects, only when you need objects. `flatten(simplices)` turns a list
  back into a complex (the form every function that takes a complex wants),
  and `flatComplexStats(complex)` counts vertices and simplices per dimension.
- **The simplex order.** Every complex comes in a filtration order: values
  non-decreasing, every face before its cofaces, the vertices of a simplex in
  decreasing order. The Rips builders and `computePersistence` use one
  documented order: by value (-0 equal to +0), then by dimension, then by
  colex order of the vertex ids (largest vertex first, then the next largest;
  GUDHI's reverse lexicographic order within a dimension). It depends on the
  complex only, so `computePersistence` lists its pairs in the same order
  whatever order the simplices or their vertices were given in. Since
  2026-10-05 the k-fold, ellipsoid, wing, box, full Čech and witness builders
  use it too; weighted alpha and Delaunay–Čech keep the simplex-tree order
  (value, then reverse lexicographic across dimensions); cubical cells come in
  bitmap order (value, dimension, bitmap position). Pairs come per dimension:
  finite pairs by death simplex, then essential classes by birth simplex.
- **Explicit complexes must be closed and monotone.** `computePersistence`,
  `computeBettiNumbers` and `computeBettiCurve` take a complex in which every
  face of every simplex is listed (its vertices included) and no face has a
  larger value than a coface; no simplex may be listed twice or list a vertex
  twice. Anything else is refused with a message naming the simplex. Earlier
  versions read the list as GUDHI's `insert_simplex_and_subfaces` does, adding
  missing faces and lowering a face to its smallest coface without a word.
  Every builder's output is closed and monotone except the Čech builder's,
  whose values can sit one ulp out of order: use `computeCechPipeline`, which
  lowers them as before.

See [numerical contracts and fresh oracle checks](docs/NUMERICAL_CONTRACTS.md)
for exact simplex pairing, distance units and tolerances, experimental scopes,
convergence evidence, and commands that regenerate references in temporary directories.

## Development

### Available Scripts

```bash
# Build everything (TypeScript + WebAssembly)
npm run build

# Build only WebAssembly module
npm run build:wasm

# Rust core: rustfmt check, clippy -D warnings, native tests
npm run test:rust

# Build only TypeScript
npm run build:ts

# Watch TypeScript changes during development
npm run dev

# Type checking without emitting files
npm run typecheck

# Run all tests
npm test

# Prepare release tarball (for GitHub Releases)
npm run prepare:release

# Build the TypeDoc API reference into docs/api/ (gitignored, built on demand)
npm run docs

# Regenerate the README API Reference section from the wrapper source
npm run docs:api
```

The README's API Reference section below is generated from
`src/persistent_cohomology.ts`; edit the JSDoc there, not the README.
`npm run docs:api:check` fails when the two disagree, and so does
`test/api_reference.test.mjs`.

### Build Configuration

The build script supports environment variables:

```bash
# Debug build with symbols
BUILD_MODE=debug npm run build:wasm

# Size-optimized build
BUILD_MODE=size npm run build:wasm
```

## Usage Examples

### Rips Complex and Persistence

> **Experimental.** `computeRipsComplex` builds the complex GUDHI's `Rips_complex` builds — same simplices, every value bit — by clique enumeration in the Rust core, without a simplex tree. For the diagram alone, `computeRipsPersistence(points, dimension, maxDim, threshold?, modulus?)` skips the complex: the Rust core computes the pairs of H0 to H`maxDim` with GUDHI's values (see "Rust Persistence Core" below).

```typescript
import { GudhiPersistentCohomology, materialize } from './dist/persistent_cohomology.js';

const gudhi = new GudhiPersistentCohomology();
await gudhi.initialize();

// 2D point cloud
const points = [
  0, 0,
  1, 0,
  0, 1,
  1, 1
];

// Compute Rips complex (typed arrays; points may also be a Float64Array)
const complex = gudhi.computeRipsComplex(
  points,
  2,          // dimension
  1.5,        // max edge length
  2           // max simplex dimension
);
console.log('Simplices:', complex.filtrations.length);

// Compute persistent homology: Float64Array [dimension, birth, death] * m
const pairs = gudhi.computePersistence(complex, 2);
const list = materialize(pairs);

console.log('Found', list.length, 'persistence pairs');
console.log('H0 pairs:', list.filter((p) => p.dimension === 0).length);
console.log('H1 pairs:', list.filter((p) => p.dimension === 1).length);

gudhi.dispose();
```

### Čech Complex

```typescript
// Čech complex uses minimal enclosing ball radius
const cechComplex = gudhi.computeCechComplex(
  points,
  2,          // dimension
  1.0,        // max radius
  2           // max simplex dimension
);

console.log('Čech complex has', cechComplex.filtrations.length, 'simplices');
```

`computeCechComplex` is the full Čech complex: every vertex set whose
enclosing ball is within the radius, which grows combinatorially (1,994,733
simplices for 2,000 points on a noisy torus at radius 0.15). For its
**persistence** use `computeCechPipeline`: for points in dimension 1 to 3 it
computes on the Delaunay–Čech complex, the faces of the Delaunay triangulation
valued by the same enclosing-ball radii, whose diagram is the Čech diagram
(Bauer and Edelsbrunner, Trans. AMS 2017); it has 41,718 simplices there, and
the call takes 29 ms instead of 4.9 s (`benchmarks/delaunay_cech/RESULTS.md`):

```typescript
const { pairs } = gudhi.computeCechPipeline(points, 3, 0.15, 3);
// the same diagram as computeCechComplex + computePersistence in every
// dimension below maxSimplexDimension (3 here), value bits included

const dc = gudhi.computeDelaunayCechComplex(points, 3, 0.15); // the complex itself
```

In dimension `maxSimplexDimension` itself, a truncated full Čech complex has
classes only the truncation creates (cycles the missing simplices would fill);
`computeCechPipeline` no longer reports them, and reports nothing in
dimensions at or above the dimension of the points, where the Čech diagram is
empty. Since 2026-10-05 `computeCechPipeline({ withSimplices: true })` and
`buildCechComplexHandle(...).simplices()` return the Delaunay–Čech complex for
points in dimension 1 to 3; for the full complex call `computeCechComplex`.
Repeated points keep their first copy. Degenerate
input (lattices, cospherical, collinear, coplanar and repeated points) is
handled by the triangulation's symbolic perturbation rather than a fallback;
what that guarantees is in [WASM_HONESTY.md](WASM_HONESTY.md), row
"Delaunay–Čech".

### Ellipsoid Complex (Rips-type)

The Rips-type ellipsoid complex of [arXiv:2408.11450](https://arxiv.org/abs/2408.11450) (Canova, Kališnik, Moser, Rieck, Žegarac). Each point gets an anisotropic ellipsoid oriented by a local PCA frame, an edge appears when two ellipsoids first touch, and higher simplices come from flag expansion.

This is a **flag complex**, which is what the paper builds and says it builds (Def. 2.2: "the Rips-type ellipsoid complex is a *flag complex*"). It is **not a nerve** and no nerve lemma applies to it. The paper's §2.1 considers the Čech-like nerve variant and rejects it as computationally too expensive; this package implements that variant separately as `computeEllipsoidCechComplex` below.

Filtration values are **twice the birth radius** — the Rips-comparable scale, in the same units as a Rips edge length. So `axesMode = 1` (isotropic ellipsoids, i.e. balls) reproduces the Rips filtration exactly, and `maxFiltration` is in those same units. This matches the reference implementation's own radius-to-Rips conversion.

```typescript
const ellipsoidComplex = gudhi.computeEllipsoidRipsComplex(
  points,
  2,          // ambient dimension (2 or 3 only; higher is out of scope)
  17,         // k: local PCA neighbourhood, counting the point itself
  2,          // axesMode: tangent-to-normal semi-axis ratio q >= 1, or 'pca'
  2,          // max simplex dimension
  0.5         // maxFiltration (optional) — pass one for anything but small clouds
);

console.log('Ellipsoid complex has', ellipsoidComplex.filtrations.length, 'simplices');
```

`axesMode` is either a ratio `q >= 1` (the leading `dimension - 1` semi-axes have length 1, the remaining normal one has length `1/q`) or the string `'pca'`, which takes the semi-axes from the normalized local singular values with a 1e-4 floor. The paper reports `'pca'` performing slightly worse than a fixed ratio (Appendix 8.1, Fig. 14); `k = 17`, `q = 2` are its best reported classification settings (§8.2).

Without `maxFiltration` every pair of ellipsoids eventually touches, so the proximity graph is complete and flag expansion enumerates all C(n,3) triples — the same behaviour the Rips builder has for the same reason. A cutoff both keeps the graph sparse and lets the pruning bound skip pairs before the solver runs. See [benchmarks/RESULTS_ELLIPSOID.md](benchmarks/RESULTS_ELLIPSOID.md).

For renderers, `computeEllipsoidGeometry` returns the fitted ellipsoids themselves — the same fit the complex uses, so the two are always consistent:

```typescript
const geometry = gudhi.computeEllipsoidGeometry(points, 2, 17, 2);
// geometry[i] = { center, frame, semiAxes }
// At filtration value f, ellipsoid i has semi-axes (f / 2) * semiAxes[a] along frame[a].
### Ellipsoidal Čech Complex (a true nerve)

The ellipsoidal Čech complex of [arXiv:2606.01548](https://arxiv.org/abs/2606.01548) (Giunti, Hill, Ye). Same ellipsoids as the Rips-type builder above — same local-PCA fitting, same options, same filtration scale — but a simplex enters only when the ellipsoids of **all** its vertices share a common point, not when they merely touch pairwise.

This one **is a nerve**, and the argument is short enough to state rather than cite:

1. At every radius the sets are ellipsoids, hence convex.
2. An intersection of convex sets is convex, so every subfamily intersection is empty or contractible.
3. A cover whose finite intersections are all contractible is a *good cover*, and the nerve lemma applies to it.
4. The complex built here is by definition that nerve.
5. Growing the radius induces the inclusions of covers and hence of nerves, so the statement holds at every scale simultaneously.

So the persistence of this filtration is the persistence of the growing union of ellipsoids — a guarantee the flag complex does not have, because pairwise intersection does not imply a common point. (The source paper's Fig. 1 is exactly three ellipses that meet pairwise long before they meet as a triple.)

```typescript
const nerve = gudhi.computeEllipsoidCechComplex(
  points,
  2,          // ambient dimension (2 or 3 only)
  8,          // k: local PCA neighbourhood, counting the point itself
  2,          // axesMode: tangent-to-normal semi-axis ratio q >= 1, or 'pca'
  2,          // max simplex dimension
  4.5         // maxFiltration (optional) — pass one for anything but small clouds
);
```

Filtration values are **twice the birth radius**, exactly as `computeEllipsoidRipsComplex` emits them, so the two are directly comparable value for value. Note that `computeCechComplex`, the Euclidean minimum-enclosing-ball builder, emits the *radius* instead — comparing against it means halving these values.

Two things you can check, and which the test suite does:

- **`axesMode = 1` reproduces `computeCechComplex`.** With isotropic ellipsoids the minimal intersection radius of a family is the minimum enclosing ball radius of its centres, so the two builders agree simplex for simplex (measured to 1.8e-16 in 2D and 3.0e-16 in 3D).
- **The nerve is a subcomplex of the flag complex, never the reverse**, and each shared simplex is born no earlier in it. The 1-skeletons are *bit-identical*, because the minimal intersection radius of a pair is the pairwise touch radius.

What the difference buys is a property of the cloud, not a constant. On the `noisy_circle_2d` fixture (60 points, `k = 8`, `q = 2`) the H1 loop is born at the same value in both and dies at 3.585 in the nerve against 2.459 in the flag complex — a lifetime of 3.3067 against 2.1810. Over all 34,220 triangles the nerve/flag birth ratio has median 1.000000, p99 1.3428 and maximum 1.5219, so the max-of-edges shortcut is exact for the typical triple and badly optimistic for a fifth of them. On the `ellipse_2d` fixture the same comparison gains only 1.2%. Both numbers are pinned in `test/canonical_datasets.test.mjs`.

Birth times come from a solver with a **two-sided certificate**: any point bounds the radius above (it is a common point at that radius), and any weight vector in the probability simplex bounds it below through convex duality. Both bounds are valid at every iterate, so the enclosure is correct whatever the iteration does and the tolerance is a certified relative error rather than a convergence anecdote. See `src/geom/ellipsoid_cech.hpp` and the oracle rows in [WASM_HONESTY.md](WASM_HONESTY.md).

Cost: without `maxFiltration` every family eventually shares a point, so the complex is the same *set* of simplices as the uncapped flag complex and every triple costs a solve rather than a max of three numbers (measured on 60 points with a full 2-skeleton: 94–115 ms against 40–46 ms). Pass a cutoff.

### Wing Complex (2D, flag / Rips-type)

Written in this repository from Weng–Zhao, *Persistent homology via curvature-adaptive wing complexes*, AIMS Mathematics 11(1):785–809, 2026, doi:[10.3934/math.2026034](https://doi.org/10.3934/math.2026034); the authors' code is in an unreleased fork of a-zeg/ellipsoids (as of 2026-08-31), so there is no reference implementation to compare against. **2D only.** The complex is the **flag complex (Rips-type)** of pairwise wing intersection — not a nerve.

```typescript
// points2d is a flat [x0,y0,x1,y1,...] cloud. normalsOrK is either k
// (estimate inward/outward unit normals on k nearest neighbours) or a
// flat 2n array of unit normals (exact-sampling / fixture mode).
const wingComplex = gudhi.computeWingComplex(
  points2d,   // 2D only
  1 / 3,      // q in [0, 1]
  Math.PI / 2,// theta in (0, π/2]
  6,          // k, or a 2n normal array
  2           // max simplex dimension
);

console.log('Wing complex has', wingComplex.filtrations.length, 'simplices');
```

For renderers, `computeWingGeometry` returns the wings themselves — the same normals the complex was built from, so the two can never disagree:

```typescript
const wings = gudhi.computeWingGeometry(points2d, 1 / 3, Math.PI / 2, 6);
// wings[i] = { point, normal, normalSource, curvatureRadius, neighborhoodScale, outline }
// At scale eps, wing i is the hexagon point + eps * outline[v], v = 0..5
// (outline order A, B, C, D, C', B'). No further estimation needed.
const eps = 0.4;
const polygon = wings[0].outline.map(([ox, oy]) => [
  wings[0].point[0] + eps * ox,
  wings[0].point[1] + eps * oy
]);
```

This matters more here than it does for the ellipsoids. In `k` mode the builder *estimates* the normals, and a wing is defined by its normal: re-estimating them in a renderer produces a different wing than the one whose birth is on the barcode. So the readback is the builder's own — feeding `wings.flatMap((w) => w.normal)` back in as `normalsOrK` reproduces the `k`-mode complex **bit for bit**, which `test/wing.test.mjs` pins on `noisy_circle_2d`, `ellipse_2d`, `dogbone_2d` and a unit circle across 24 (cloud, k, q, θ) combinations.

`normalSource` says where each normal came from — `'supplied'`, `'osculating'` (the circle fit) or `'tangent'` (the fit was singular or its radius exceeded 1e6 times the local kNN scale, so the PCA tangent took over). `curvatureRadius / neighborhoodScale` is the ratio that clamp tests, so you can see how close a point came to the fallback. Estimated normals carry the failure modes the source paper never addresses, because it uses exact second-derivative normals: at an inflection the osculating centre jumps sides and the normal flips, noise can reverse a wing outright, and `k` has to sit between the noise scale and the feature scale. A wing drawn from an estimated normal is exactly as trustworthy as the birth that normal produced — no more.

### k-Fold Cover Complex (multicover, fixed k)

**Guarantee: exact (order-k Delaunay nerve).** The sublevel sets of this
filtration are homotopy equivalent to the k-fold cover
`Cover_k(X, r) = {x : |B(x, r) ∩ X| ≥ k}` at every radius, and the equivalence
commutes with the inclusions — the "Almost Nerve" lemma of Edelsbrunner and
Osang, *The Multi-cover Persistence of Euclidean Balls*, SoCG 2018 (LIPIcs
99:34; journal version Discrete Comput. Geom. 65 (2021) 1296–1313). So the
persistence of this filtration **is** multicover persistence; it is not an
approximation and carries no `(1+ε)` tag. `k = 1` is the ordinary alpha
complex.

Note that the naive "k-wise Čech complex" is *not* a model for `Cover_k`:
k-wise ball intersections need not be contractible, so their nerve is not a
nerve. The correct model is the order-k Delaunay mosaic.

Built level by level from a single order-1 weighted Delaunay triangulation per
level (Edelsbrunner and Osang, *A Simple Algorithm for Higher-order Delaunay
Mosaics and Alpha Shapes*, arXiv:2011.03617, Algorithm 1) over the vendored
Geogram PSM — no CGAL, no 4-dimensional triangulation.

Vertex ids in the result index into `mosaicVertices`, **not** into `points`: a
vertex of the order-k mosaic stands for a k-subset of the input (the k points
nearest to its order-k Voronoi domain).

```typescript
// The 4-fold cover of a 3D point cloud, up to squared radius 4
const kfold = gudhi.computeKFoldCoverComplex(
  points,     // flat [x, y, z, ...], unweighted
  4,          // k: cover multiplicity
  4.0,        // max squared radius (optional, must be positive; omit = unbounded)
  3           // max simplex dimension (optional; the mosaic is 3-dimensional)
);

console.log('mosaic vertices:', kfold.mosaicVertices.length);
console.log('vertex 0 stands for points', kfold.mosaicVertices[0]);  // e.g. [3, 17, 42, 88]
console.log('simplices:', kfold.filtrations.length);

const pairs = gudhi.computePersistence(kfold, 3); // over Z/3
```

Limits worth knowing:

- **Unweighted points only.** The level-by-level construction rests on Theorem 5
  of arXiv:2011.03617, which does not hold for weighted points; weighted input
  is rejected rather than silently accepted.
- **3D only**, and the input must have full 3D affine rank — coplanar,
  collinear and coincident clouds throw instead of degrading. Duplicate points
  are rejected by name, and so is exactly cospherical input that makes two
  order-k sites coincide: an integer grid or an unjittered close packing does
  that from `k = 2` on, so **jitter your lattices** (the FCC/HCP experiment
  below does). This is not a determinism caveat — see the next bullet.
- **Reproducible bit for bit**, including on cospherical input, because the
  per-level weighted Delaunay is called with an insertion order of our own
  rather than Geogram's randomized BRIO order. This complex is the exception to
  the Reproducibility row of WASM_HONESTY.md.
- **Cost grows quickly with k.** Measured on a jittered FCC packing of 512
  spheres at k = 4: 19,418 mosaic vertices and 414,941 simplices, built in
  1.4 s natively at `-O2`. Bounding `maxSquaredRadius` is the usual way to keep
  a browser call cheap.
- Generically the mosaic is **not simplicial** for k ≥ 2 in 3D (generation-2
  cells are octahedra). Each is split along a main diagonal, with the new
  simplices carrying the cell's own radius, so every sublevel set is a
  subdivision of the mosaic's rather than a different space.
- Filtration values are **squared** radii, as in the alpha complex.
- `maxSquaredRadius` is optional. Omit it for no bound; a supplied value must be
  positive (a non-positive cutoff throws rather than being reinterpreted as
  "unbounded").
- `diagnostics.clampedCells` counts the mosaic **cells** that came out
  `+Infinity` because their squared radius exceeded the scale-aware degeneracy
  bound, over all radii. Equal-radius rhomboids come in intervals, so this is
  larger than the number of circumspheres that tripped the bound; see
  WASM_HONESTY.md.

### Box Filtration (2D/3D, a nerve)

Written in this repository from the definitions of Alvarado, Gupta and
Krishnamoorthy, *Box Filtration*, [arXiv:2404.05859](https://arxiv.org/abs/2404.05859).
The repository the paper names (github.com/pragup/Box-Filteration) returned
404 when checked on 2026-09-01, so there is no reference implementation to
compare against.

Each point starts as a degenerate box and grows, one step of π at a time,
inside the l∞ ball of radius `j·π` around itself. Growth is worth taking when
it covers other points — each worth `alpha` — for less than it costs in added
width, each unit of which costs `1 - alpha`. Because the boxes grow
asymmetrically and at different rates per axis, the cover adapts to how the
points are actually laid out, which is the point of the construction.

**Guarantee: this one is a nerve.** Axis-aligned boxes have the Helly property
axis by axis, so a family of boxes that intersects pairwise already shares a
common point (the paper's Lemma 2.24). The flag complex of the box-intersection
graph therefore *is* the nerve of the cover, and the nerve lemma applies in
full. That is the opposite of the situation for the wing and ellipsoid
complexes above, which are flag complexes with no nerve claim available.

```typescript
const box = gudhi.computeBoxFiltration(
  points,     // flat [x, y, ...] or [x, y, z, ...]
  2,          // dimension: 2 or 3
  0.1,        // π: the growth step AND the filtration grid
  0.5,        // alpha in [0, 1]: how eagerly boxes grow
  undefined,  // maxSteps (optional; omit to run to the paper's m)
  2,          // max simplex dimension (optional)
  false       // includeBoxes: also return every box at every step
);

console.log('steps:', box.numSteps, 'edges:', box.numEdges);
const pairs = gudhi.computePersistence(box, 2);
```

**Filtration values are quantized to multiples of π.** This is the
construction, not a rounding artefact: boxes grow in whole steps, so every
birth and death is exactly `j·π`. Three consequences:

- A bar one step long means "appeared and vanished between two consecutive grid
  values". It is a statement about the resolution you chose, not about noise.
- Halving π doubles the resolution and roughly doubles the cost. On the
  `dogbone_2d` fixture at α = 0.5, π = 0.3 loses the neck-corridor loop
  entirely, π = 0.1 shows all three features at 2, 2 and 1 steps, and π = 0.05
  shows them at 4, 4 and 2.
- Diagrams computed at different π are not comparable bar for bar; a bottleneck
  distance between them largely measures the difference in grids.

Other limits worth knowing:

- **2D and 3D only**, point cover only. The paper's pixel cover, box mapper and
  k-optimal expansion are not implemented.
- **Duplicate points are accepted** and connect at filtration 0, as do
  collinear clouds and a single point. This differs from the k-fold cover,
  which rejects duplicates because they break the order-k mosaic; here a
  duplicate is just two cover elements that always coincide.
- **Reproducible bit for bit** on all input, degenerate included. The step
  index is an integer, box corners come from closed-form interval arithmetic,
  and the intersection tests are exact interval comparisons with no epsilon.
- **`alpha` is the interesting knob.** At `alpha = 0` boxes never grow and the
  complex stays discrete; at `alpha = 1` every box fills its whole
  neighbourhood, which makes the result the l∞ Rips filtration sampled on the
  grid. Values around 0.5 are what the paper's experiments use.
- **Uncapped runs end in a complete complex**, because the paper's `m` is the
  first step whose neighbourhood covers the whole cloud. Use `maxSteps` to stop
  earlier; `maxBirthStep` reports the last step at which anything was born.
- **No LP solver ships.** The paper solves a linear program per box per step.
  That program does not separate per coordinate — a counterexample is pinned in
  the native suite — but its objective is L♮-convex, so exact steepest descent
  with a closed-form line search finds the global optimum, and an exact
  zero-cost widening pass replaces the paper's binary search for the largest
  optimal box. `diagnostics.iterationCapHits` must be 0.
- `includeBoxes` returns `boxes[step][i] = { lower, upper }` for renderers that
  want to draw the cover growing. It is opt-in because it costs
  `(numSteps + 1) · n` box records.

### Euclidean Witness Complex

*Weak* (relaxed) witness complex only, written from the definitions (de Silva and Carlsson 2004, relaxed as in Boissonnat, Guibas and Oudot 2009; they are stated at the top of `src/geom/witness_complex.hpp`): the semantics of GUDHI's `Euclidean_witness_complex`, the same complex wherever the landmarks agree; strong witness complex is not implemented. Landmarks are chosen from the input points by deterministic farthest-point sampling (the greedy permutation, fixed starting index 0, an exact tie to the smallest index) — not random, so the same input always produces the same landmark set. The sampler is an edited port of GUDHI's `choose_n_farthest_points`, which breaks exact ties by its own slot order, as this package did until 2026-10-05, so grids and repeated points can get other landmarks than they did. Vertex ids in the result index into the internally chosen landmark subset (in farthest-point selection order), not into the original `points` array.

```typescript
// numLandmarks landmarks are sampled from points via farthest-point sampling
const witnessComplex = gudhi.computeEuclideanWitnessComplex(
  points,
  2,          // dimension
  10,         // numLandmarks
  0.5,        // max alpha^2 (squared relaxation parameter)
  2           // max simplex dimension
);

// Typed arrays, like every builder: simplex i is
// vertices.subarray(offsets[i], offsets[i + 1]), entered at filtrations[i],
// in the documented order (value, dimension, colex).
const { vertices, offsets, filtrations } = witnessComplex;
console.log('Witness complex has', filtrations.length, 'simplices');
const simplices = materialize(witnessComplex); // { vertices, filtration }[] on request
```

`points` may be a plain array or a `Float64Array`. Nearest landmarks come from
the kd-tree in `src/geom/kdtree.hpp` (2D and 3D, more than 64 landmarks) or a
scan of all landmarks (otherwise), computed only as far as the enumeration
reads them.

### Bottleneck and Wasserstein Distance

```typescript
// Two persistence diagrams (Float64Array pairs; PersistencePair[] works too)
const diagram1 = gudhi.computePersistence(complex1);
const diagram2 = gudhi.computePersistence(complex2);

// Bottleneck distance (L∞ metric)
const bottleneck = gudhi.computeBottleneckDistance(diagram1, diagram2);

// Exact q-Wasserstein optimal transport (the bottleneck above is exact too)
const wasserstein = gudhi.computeWassersteinDistance(
  diagram1,
  diagram2,
  2  // q parameter
);

console.log('Bottleneck distance:', bottleneck);
console.log('2-Wasserstein:', wasserstein);

// Explicit legacy fallback: one-sided greedy approximation, not OT
const wassersteinGreedy = gudhi.computeWassersteinDistanceGreedy(diagram1, diagram2, 2);
```

### Betti Curves

One persistence computation of the whole complex; each curve is then read
off the sorted births and deaths, so the cost is O((pairs + grid) log pairs)
on top of that. The grid may be in any order.

```typescript
// Betti numbers at specific filtration values
const filtrationValues = [0, 0.5, 1.0, 1.5, 2.0];
const curves = gudhi.computeBettiCurve(complex, filtrationValues);

// One Uint32Array per dimension: curves[d][i] = β_d at filtrationValues[i]
console.log('β1 at t=1.0:', curves[1][2]);
```

### Persistence Landscapes

```typescript
// Compute 1st and 2nd landscape functions
const evaluationPoints = Array.from({length: 100}, (_, i) => i * 0.1);

const landscape1 = gudhi.computePersistenceLandscape(
  pairs,  // Float64Array pairs or PersistencePair[]
  1,      // first landscape
  evaluationPoints
);

const landscape2 = gudhi.computePersistenceLandscape(
  pairs,
  2,      // second landscape
  evaluationPoints
);

console.log('Max λ₁(x):', Math.max(...landscape1));
console.log('Max λ₂(x):', Math.max(...landscape2));
```

### Persistence Images

```typescript
// Convert persistence diagram to 2D image for ML
const image = gudhi.computePersistenceImage(
  pairs,      // Float64Array pairs or PersistencePair[]
  [20, 20],   // 20x20 resolution
  'auto',     // automatic bounds from data
  0.1,        // Gaussian sigma
  1.0         // linear weighting
);

// Access flattened image array
console.log('Image size:', image.width, 'x', image.height);
console.log('Pixels:', image.image.length);
console.log('Bounds:', image.bounds);

// Reshape to 2D for visualization
const image2D = [];
for (let y = 0; y < image.height; y++) {
  const row = image.image.slice(
    y * image.width,
    (y + 1) * image.width
  );
  image2D.push(row);
}
```

### Cubical Complex (for Images)

The cubical methods below use a **top-dimensional-cell filtration
(T-filtration)**: each input number belongs to a pixel/voxel. The complex
builders return every cell as typed arrays, in bitmap order (value,
dimension, bitmap position): `{ shape, cells, dimensions, filtrations }`,
where `cells[i]` is the cell's position in the bitmap, numbered as GUDHI's
`Bitmap_cubical_complex` numbers it (axis i has `2 * shape[i] + 1` positions,
axis 0 fastest; pixel `(p0, p1, ...)` is the cell at `(2 p0 + 1, 2 p1 + 1,
...)`), `dimensions[i]` its dimension and `filtrations[i]` its value (the
smallest value of the pixels containing it; -0 when those pixels carry both
-0 and +0, the minimum in the IEEE total order). They are computed by the
Rust core, without building a bitmap.

**Axis order.** Input arrays are row-major — x varies fastest, then y, then z.
The explicit `dimensions` argument follows GUDHI's bitmap convention, where
`dimensions[0]` is the **fastest-varying** axis: `[width, height]` for an
image, `[width, height, depth]` for a volume. The `*2D` / `*3D` convenience
methods take `(data, width, height[, depth])` and build that vector for you,
and the result's `shape` reports it in the same order. Passing
the reverse order does not transpose the picture; it reads the flat array with
the wrong stride, which is a no-op only when the grid is square.

```typescript
// 1D example (time series): 11 cells, the first the vertex at value 0.5
const timeSeries = [1.0, 2.5, 1.5, 3.0, 0.5];
const cubical1D = gudhi.computeCubicalComplex([5], timeSeries);
// cubical1D.cells, cubical1D.dimensions, cubical1D.filtrations: typed arrays

// 2D example (grayscale image)
const imageData = [
  1.0, 2.0, 1.0,
  2.0, 3.0, 2.0,
  1.0, 2.0, 1.0
];
const cubical2D = gudhi.computeCubicalComplex2D(imageData, 3, 3);

// 3D example (volumetric data)
const volumeData = new Array(2 * 2 * 2).fill(0).map((_, i) => i);
const cubical3D = gudhi.computeCubicalComplex3D(volumeData, 2, 2, 2);
```

For a 2D **vertex lower-star filtration (V-filtration)**, use the separate
method below. Its input values belong to grid vertices; every edge and square
enters at the maximum value of its incident vertices. The implementation is
the Rust core's primal/planar-dual union-find over F₂ (Le Breton,
arXiv:2606.04801, §§3.1 and 4.1; a C++17 one in `src/geom` until 2026-10-05),
compiled into the module. It returns positive-length H₀ and H₁ intervals and the
essential H₀ interval; zero-length intervals are omitted.

```typescript
const vertexValues = [
  0, 0, 0,
  0, 5, 0,
  0, 0, 0,
];
const vertexPersistence = gudhi.computeCubicalPersistenceFromVertices2D(
  vertexValues,
  3,
  3
);
// H0: [0, Infinity), H1: [0, 5)
```

This first implementation follows the primal/dual union-find construction in
Le Breton, *Fast Cubical Persistent Homology on 2D and 3D Images via
Union-Find, Pruning, and Lookup Tables* ([arXiv:2606.04801](https://arxiv.org/abs/2606.04801)).
It does not copy the authors' source code or generated lookup-table artifacts.
The current API covers 2D V-filtrations only; it does not yet implement the
paper's 3D algorithm or its lookup-table optimizations.

### Zigzag Persistence

Zigzag persistence allows insert and remove operations. The JSON ground-truth fixture (`test/ground_truth.json` → `zigzag_persistence`) is **insert-only** — a growing triangle with no deletions (standard persistence through the zigzag API). True insert-then-remove coverage: GUDHI's C++ documentation examples (`test/zigzag_ground_truth.test.mjs`), 24 Dionysus 2 sequences (`test/python_zigzag.test.mjs`), and the barcodes the GUDHI engine gave before it was removed (`test/no_gudhi.test.mjs`).

```typescript
import { GudhiPersistentCohomology, createInsertOp, createRemoveOp } from './dist/persistent_cohomology.js';

const gudhi = new GudhiPersistentCohomology();
await gudhi.initialize();

// Build a sequence of operations
const operations = [
  createInsertOp(0, [], 0, 0.0),       // Insert vertex 0 at t=0.0
  createInsertOp(1, [], 0, 0.1),       // Insert vertex 1 at t=0.1
  createInsertOp(2, [0, 1], 1, 0.2),   // Insert edge {0,1} at t=0.2
  createRemoveOp(2, 0.5),              // Remove edge at t=0.5
];

// Index-based zigzag (birth/death by operation index)
const result = gudhi.computeZigzagPersistence(operations);
console.log(result.bars);
// [{ dimension: 0, birth_index: 1, death_index: 2 }, ...]

// Filtered zigzag (birth/death by filtration value)
const filtered = gudhi.computeFilteredZigzagPersistence(operations);
console.log(filtered.bars);
// [{ dimension: 0, birth_value: 0.1, death_value: 0.2 }, ...]

// One engine: the FastZigzag conversion (Dey and Hou, ESA 2022,
// arXiv:2204.11080) turns the zigzag into one ordinary filtration of a cone,
// reduced over Z/2 by persistent cohomology. Z/2 only, no representative
// cycles. Measurements: docs/ZIGZAG_BACKEND.md.
```

### Representatives of Rips Bars

`computeRipsPersistence` returns pairs. `computeRipsPersistenceWithRepresentatives`
(the Rust core) returns the same pairs plus a representative for every pair in
the dimensions you ask for. The default, `{ kind: 'cycles' }`, is the cycle the
bar stands for: a chain of simplices on the cloud, the thing to draw (finite
bars only). `{ kind: 'cocycles' }` returns cocycles instead, for every bar, as
ripser.py's `do_cocycles` does. `dimensions: []` returns the diagram alone.

```typescript
import { GudhiPersistentCohomology, materialize } from './dist/persistent_cohomology.js';

const gudhi = new GudhiPersistentCohomology();
await gudhi.initialize();

// Eight points on the unit circle.
const points = [];
for (let i = 0; i < 8; i++) {
  points.push(Math.cos((2 * Math.PI * i) / 8), Math.sin((2 * Math.PI * i) / 8));
}

const result = gudhi.computeRipsPersistenceWithRepresentatives(
  points,
  2,                        // ambient dimension
  1,                        // maxDim: compute H0 and H1
  Number.POSITIVE_INFINITY, // threshold
  2,                        // modulus (Z/2)
  { dimensions: [1] }       // cycles (the default kind) for H1 only
);

// The pairs and the representatives come back as typed arrays (result.pairs
// is [dimension, birth, death] * m); materialize() builds the objects.
const [loop] = materialize(result);
console.log(loop.dimension);    // 1
console.log(loop.birth);        // 0.7653668647301798  = 2 sin(pi/8), the side
console.log(loop.death);        // 1.8477590650225735  = 2 sin(3 pi/8)
console.log(loop.simplices);    // [[0,1],[1,2],[3,4],[5,6],[4,5],[6,7],[2,3],[0,7]]
console.log(loop.vertices);     // [0, 1, 2, 3, 4, 5, 6, 7]
console.log(loop.pairIndex);    // 8: materialize(result.pairs)[8] is the bar it stands for

const [cocycle] = materialize(gudhi.computeRipsPersistenceWithRepresentatives(
  points, 2, 1, Number.POSITIVE_INFINITY, 2, { kind: 'cocycles', dimensions: [1] }
));
console.log(cocycle.simplices); // [[0,7],[0,6],[1,7]]

gudhi.dispose();
```

The eight edges are the octagon itself, in filtration order. Every simplex of
a cycle has diameter at most its `birth`, at least one attains it, and the
chain is a cycle over `Z/modulus` that becomes a boundary at `death`. The
cocycle is the birth edge plus two of the chords: zero on the boundary of every
triangle that enters before the death, so it is a cocycle until then.
Representatives are not unique and these are not the shortest ones — see
`docs/RIPS_REPRESENTATIVES.md`. The result itself is typed arrays
(`RipsRepresentatives`): representative i stands for pair `pairIndex[i]`, its
simplices are `simplexOffsets[i] .. simplexOffsets[i + 1]` (coefficients at
the same positions of `coefficients`), and their vertex ids
`vertices[vertexOffsets[i] .. vertexOffsets[i + 1]]`.

### Volume-Optimal Cycles

> **Experimental.** The merge-tree path covers (n-1)-homology on convex
> triangulations in R^n only. It is not general-q volume-optimal cycles and it
> is not HomCloud parity; see `docs/VOLUME_OPTIMAL_CYCLE.md`.

Inverse persistent homology: given a finite pair, return the cycle that bounds
the smallest volume, and that volume as a list of top-dimensional simplices.
`computeVolumeOptimalCycle` answers for one pair,
`computeVolumeOptimalCyclesMergeTree` for every finite pair at once.

```typescript
import { flatten, materialize } from './dist/persistent_cohomology.js';

// A hollow tetrahedron: the last triangle closes the shell at 3, the solid
// fills it at 4, so H2 has one bar (3, 4).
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

// The complex goes in as typed arrays (flatten() a list) and the cycles come
// back as typed arrays (VolumeOptimalCycles); materialize() builds the objects.
const complex = flatten(simplices);
const [shell] = materialize(gudhi.computeVolumeOptimalCyclesMergeTree(complex, 3));
console.log(shell.found);            // true
console.log(shell.method);           // 'merge_tree'
console.log(shell.dimension);        // 2
console.log(shell.birth, shell.death);      // 3 4
console.log(shell.cycleVertices);    // [0, 1, 2, 3]
console.log(shell.cycleSimplices);   // [[0,1,2],[0,1,3],[0,2,3],[1,2,3]]
console.log(shell.volumeSimplices);  // [[0,1,2,3]]

// The same answer for one pair you already have from computePersistence:
const [one] = materialize(gudhi.computeVolumeOptimalCycle(complex, 3, 3, 4));
```

`cycleSimplices` is the boundary you draw; `volumeSimplices` is what it
encloses. `found` is `false` when the pair has no merge-tree answer, in which
case the other fields are empty rather than wrong.

A builder's result goes in as it comes. Points in, cycles out, without a
`Simplex` object in between:

```typescript
// A regular tetrahedron: its four faces close a cavity at squared radius 1/3,
// the solid fills it at 3/8.
const points3d = [
  { x: 0, y: 0, z: 0, weight: 0 },
  { x: 1, y: 0, z: 0, weight: 0 },
  { x: 0.5, y: Math.sqrt(3) / 2, z: 0, weight: 0 },
  { x: 0.5, y: Math.sqrt(3) / 6, z: Math.sqrt(2 / 3), weight: 0 }
];
const alpha = gudhi.computeWeightedAlphaComplex(points3d);
const cycles = gudhi.computeVolumeOptimalCyclesMergeTree(alpha, 3);
console.log(cycles.births, cycles.deaths); // Float64Array [0.3333333333333333] Float64Array [0.375]
console.log(cycles.volumeVertices);        // Int32Array [0, 1, 2, 3]: one row of n + 1 = 4 ids
const [cavity] = materialize(cycles);
console.log(cavity.volumeSimplices);       // [[0,1,2,3]]
```

### Fused build + persistence, and complex handles

Every simplicial builder (Rips, Čech, Delaunay–Čech, weighted alpha, k-fold
cover, both ellipsoid complexes, wing, box) also comes as a fused call and as a
handle, returning the same complex and the same pairs as the builder followed
by `computePersistence` (the same multiset of pairs; for Rips, which lists the
documented order, the same Float64Array, order included). One exception: for
points in dimension 1 to 3 the Čech Pipeline and Handle hold the Delaunay–Čech
complex, whose diagram is the Čech diagram (see Čech Complex above):

```typescript
const points = [0, 0, 1, 0, 0, 1, 1, 1]; // flat [x0, y0, x1, y1, ...]

// One call: build the complex and its persistence; no simplex leaves wasm.
const { pairs } = gudhi.computeRipsPipeline(points, 2, 2.0, 2);
// pairs: Float64Array [dimension, birth, death] * m, the pairs computePersistence
// returns for computeRipsComplex(points, 2, 2.0, 2), in the same order

// Ask for the complex as well, as typed arrays.
const { complex } = gudhi.computeRipsPipeline(points, 2, 2.0, 2, 2, { withSimplices: true });
const { vertices, offsets, filtrations } = complex!;
// simplex i: vertices.subarray(offsets[i], offsets[i + 1]), entered at filtrations[i]

// Keep the complex inside wasm and ask for things later.
const handle = gudhi.buildRipsComplexHandle(points, 2, 2.0, 2);
try {
  handle.persistence(2); // Float64Array
  handle.simplices();    // { vertices, offsets, filtrations }, copied out on demand
} finally {
  handle.dispose();
}
```

**Handles must be disposed.** A handle's complex lives in the wasm heap. The
JavaScript collector does not see that memory, and wasm memory never shrinks,
so call `dispose()` (idempotent), or declare the handle with `using` where
your runtime supports explicit resource management. A `FinalizationRegistry`
frees handles that were dropped without `dispose()`, but only if and when the
collector runs; it is a safety net, not the contract. `complexHandleCount()`
returns the number of complexes still held. A Rips handle keeps the clique
enumeration and computes the order and the facets on its first
`persistence()` or `simplices()`.


The fused and handle paths of the k-fold, ellipsoid, wing, box and full Čech
builders compute persistence on the builder's complex, held by the Rust core,
after lowering any face whose value exceeds a coface's; see
[`WASM_HONESTY.md`](WASM_HONESTY.md) § Čech: filtration monotonicity for the
builder where that lowering can change anything (the full Čech complex, on
input whose ties double precision cannot represent exactly;
`computePersistence` refuses such a complex). Weighted alpha and
Delaunay–Čech emit exactly monotone values and are held as the builder's
arrays.


### Rust Persistence Core

Rips persistence, cubical persistence of 2D and 3D grids and the exact diagram
distances run a persistence core written in Rust (`rust/tda-core`), linked
into the same WebAssembly module as everything else, so there is nothing
extra to load or initialize and no second wasm memory. The class methods that
use it return the pairs as one `Float64Array` `[dim, birth, death, ...]`, and
take plain arrays or `Float64Array`s. The same core builds Rips complexes,
validates and orders explicit complexes for `computePersistence`, and builds
the cells of cubical complexes.

```typescript
import { GudhiPersistentCohomology, materialize } from 'tda-wasm';

const gudhi = new GudhiPersistentCohomology();
await gudhi.initialize();

// 2D points, row-major: [x0, y0, x1, y1, ...]
const square = new Float64Array([0, 0, 1, 0, 1, 1, 0, 1]);
const rips = gudhi.computeRipsPersistence(square, 2, 1); // H0 and H1
// death is Infinity for essential classes
console.log(Array.from(rips)); // [0,0,1, 0,0,1, 0,0,1, 0,0,Infinity, 1,1,1.4142135623730951]

const ring = [100, 100, 100, 100, 100,
              100,   0,   0,   0, 100,
              100,   0, 100,   0, 100,
              100,   0,   0,   0, 100,
              100, 100, 100, 100, 100];
const pairs = materialize(gudhi.computeCubicalPersistence2D(ring, 5, 5));
console.log(pairs); // [{dimension: 0, birth: 0, death: Infinity}, {dimension: 1, birth: 0, death: 100}]
```

| Method | Input | Diagram |
|---|---|---|
| `computeRipsPersistence(points, dimension, maxDim, threshold?, modulus?)` | row-major point cloud | H0 to H`maxDim` |
| `computeRipsPersistenceFromDistanceMatrix(matrix, numPoints, maxDim, threshold?, modulus?)` | `n x n`, row-major; only the strict lower triangle is read; `Infinity` = no edge | H0 to H`maxDim` |
| `computeCubicalPersistence2D(values, width, height)` | image, x fastest; values on pixels (T) | H0, H1 |
| `computeCubicalPersistenceFromVertices2D(values, width, height)` | image, x fastest; values on vertices (V, lower star) | H0, H1 |
| `computeCubicalPersistence([width, height, depth], values, coeffField?)` | volume, x fastest, then y, then z; T-construction | H0, H1, H2 |
| `computeBottleneckDistance(ForDimension)`, `computeWassersteinDistance(ForDimension)` | persistence pairs | one number |

Rips: `threshold` is a diameter cutoff like GUDHI's `max_edge_length`
(default `Infinity`, which cuts at the enclosing radius, past which every Rips
complex is a cone, so no pair is lost); `maxDim` is at most 9; `modulus` is a
prime up to 46337 (default 2). An edge collapse runs before H2 and up, and
for H1 when the plain reduction outgrows its budget: `max(2^20, 2m)` entries
in one column (m edges) on low-dimensional data such as a noisy circle,
128 MiB otherwise. The diagram does not depend on it.

Diagrams are off-diagonal only and equal, value for value, to what the
engine's GUDHI paths returned before the routing: Rips to GUDHI's
`Rips_complex` + persistence on dimensions `0..maxDim` (with
`maxSimplexDimension = maxDim + 1`), cubical to GUDHI's bitmap at the same
coefficient field (2D diagrams and H0, H2 of volumes are the same over every
field; the field changes H1 of volumes only). Rips distances are computed in
double precision in GUDHI's order. Within a dimension the pairs come in the
engine's order, not GUDHI's. `test/engine_routing.test.mjs` checks all of this
against an oracle recorded from the unmodified engine, and
`test/rust_core.test.mjs` against the explicit-complex path in the same build
and committed GUDHI / ripser.py / CubicalRipser fixtures. Timings against GUDHI, ripser.py and
CubicalRipser on the same inputs:
[`benchmarks/rust_core/RESULTS.md`](benchmarks/rust_core/RESULTS.md).


## API Reference

### Core Types

```typescript
// A complex: what every builder returns and every complex-taking function takes
interface FlatSimplices {
  vertices: Int32Array;      // concatenated vertex ids, decreasing within a simplex
  offsets: Uint32Array;      // n + 1 entries: simplex i is vertices[offsets[i] .. offsets[i + 1])
  filtrations: Float64Array; // value of simplex i, non-decreasing
}
// Persistence pairs: Float64Array [dimension, birth, death] * m

// Cubical complex cells, in GUDHI's bitmap order
interface CubicalCells {
  shape: number[];           // grid extents, fastest axis first
  cells: Uint32Array;        // bitmap position of each cell
  dimensions: Uint8Array;    // dimension of each cell
  filtrations: Float64Array; // value of each cell
}

// Fused build + persistence
interface PipelineResult<E> {
  pairs: Float64Array;
  complex: (FlatSimplices & E) | null; // with { withSimplices: true }
  extras: E;                           // k-fold mosaic, box grid and diagnostics, ...
}

// Volume-optimal cycles: result r is the pair (births[r], deaths[r])
interface VolumeOptimalCycles {
  dimension: number;               // homology dimension, ambientDim - 1
  method: string;                  // 'merge_tree'
  births: Float64Array;
  deaths: Float64Array;
  found: Uint8Array;               // 0: no merge-tree answer, empty lists
  volumeOffsets: Uint32Array;      // rows of volumeVertices (n + 1 ids each) per result
  volumeVertices: Int32Array;
  boundaryOffsets: Uint32Array;    // rows of boundaryVertices (n ids each) per result
  boundaryVertices: Int32Array;
  cycleVertexOffsets: Uint32Array; // the cycle's distinct vertices per result
  cycleVertices: Int32Array;
}

// Rips representatives: representative i stands for pair pairIndex[i]
interface RipsRepresentatives {
  kind: 'cycles' | 'cocycles';
  pairs: Float64Array;             // [dimension, birth, death] * m
  pairIndex: Uint32Array;
  simplexOffsets: Uint32Array;     // simplices of representative i (and their coefficients)
  vertexOffsets: Uint32Array;      // their vertex ids, dimension + 1 per simplex
  vertices: Int32Array;
  coefficients: Int32Array;        // in (-modulus/2, modulus/2]
}

// The object forms materialize() builds
interface PersistencePair {
  dimension: number;    // 0=components, 1=loops, 2=voids
  birth: number;        // When feature appears
  death: number;        // When feature disappears (Infinity for essential)
}
interface Simplex {
  vertices: number[];   // Vertex ids (decreasing)
  filtration: number;   // Filtration value
}

// materialize() of VolumeOptimalCycles / RipsRepresentatives:
// VolumeOptimalCycleResult { dimension, birth, death, cycleVertices,
//   cycleSimplices, volumeSimplices, found, method } and
// RipsRepresentative { pairIndex, dimension, birth, death, simplices,
//   coefficients, vertices }

// Zigzag persistence types
interface ZigzagOperation {
  op_type: 0 | 1;       // 0=insert, 1=remove
  cell_id: number;      // Unique cell identifier
  boundary: number[];   // Boundary cell IDs (empty for vertices)
  dimension: number;    // Cell dimension
  filtration: number;   // Filtration value
}

interface ZigzagBar {
  dimension: number;
  birth_index: number;  // Operation index when born
  death_index: number;  // Operation index when died (-1 for infinite)
}

interface FilteredZigzagBar {
  dimension: number;
  birth_value: number;  // Filtration value when born
  death_value: number;  // Filtration value when died (Infinity for essential)
}
```

<!-- BEGIN GENERATED API REFERENCE -->

<!-- Generated by scripts/gen-api-reference.mjs from src/persistent_cohomology.ts.
     Do not edit by hand: run `npm run docs:api`. -->

### Methods of `GudhiPersistentCohomology`

All 61 public methods, grouped by capability. Every method except `initialize`, `isInitialized` and `dispose` throws if the module has not been initialized.

#### Simplicial complexes

Builders that return a filtered complex as typed arrays (`{ vertices, offsets, filtrations }`, plus the builder's extras; `materialize()` gives the `Simplex[]`, `flatComplexStats()` the counts). Read the filtration convention in each entry before comparing diagrams across builders: they do not all use the same scale.

##### `computeCechComplex(points, dimension, maxRadius, maxSimplexDimension?)`

```typescript
computeCechComplex(points: number[] | Float64Array, dimension: number, maxRadius: number, maxSimplexDimension: number = 3): ComplexResult
```

The Čech complex of a point cloud, as typed arrays: every vertex set whose minimal enclosing ball (MEB) has radius `<= maxRadius`, up to `maxSimplexDimension`, valued by that radius (exact geometry; a radius, not squared), in the documented order (value, dimension, colex).

Parameters:

- `points: number[] | Float64Array` — Flat array of coordinates [x0, y0, z0, x1, y1, z1, ...] (a plain array or a Float64Array)
- `dimension: number` — Spatial dimension (2 for 2D, 3 for 3D, etc.)
- `maxRadius: number` — Maximum MEB radius threshold
- `maxSimplexDimension: number` (optional, default `3`) — Maximum simplex dimension (default: 3)

Returns `ComplexResult`

Honesty: `WASM_HONESTY.md` § Implementation facts: **Geometry provenance**, **Čech: filtration monotonicity**, **Flat typed-array ABI**

##### `computeDelaunayCechComplex(points, dimension, maxRadius, maxSimplexDimension?)`

```typescript
computeDelaunayCechComplex(points: number[] | Float64Array, dimension: number, maxRadius: number, maxSimplexDimension: number = 3): ComplexResult
```

The Delaunay–Čech complex of points in dimension 1, 2 or 3, as typed arrays (the simplex-tree order: value, then reverse lexicographic): every face of the Delaunay triangulation, valued by the radius of the smallest ball enclosing its vertices — for a simplex of both complexes, the radius `computeCechComplex` gives it, bit for bit. Its persistence diagram is the Čech complex's (Bauer and Edelsbrunner, Trans. AMS 2017), from a far smaller complex; `computeCechPipeline` and `buildCechComplexHandle` use it.

Parameters:

- `points: number[] | Float64Array` — Flat coordinates [x0, y0, (z0,) x1, ...]
- `dimension: number` — Spatial dimension: 1, 2 or 3
- `maxRadius: number` — Largest enclosing-ball radius kept (a radius, not squared; `Infinity` keeps the whole triangulation)
- `maxSimplexDimension: number` (optional, default `3`) — Largest simplex dimension kept (default: 3; the triangulation has none above `dimension`)

Returns `ComplexResult`

Honesty: `WASM_HONESTY.md` § Implementation facts: **Delaunay–Čech**, **Geometry provenance**, **Flat typed-array ABI**

##### `computeEllipsoidRipsComplex(points, dimension, neighborhoodSize, axesMode, maxSimplexDimension?, maxFiltration?)`

```typescript
computeEllipsoidRipsComplex(points: number[], dimension: number, neighborhoodSize: number, axesMode: EllipsoidAxesMode, maxSimplexDimension: number = 2, maxFiltration?: number): ComplexResult
```

Compute the Rips-type ellipsoid complex from a point cloud (arXiv:2408.11450, Canova-Kališnik-Moser-Rieck-Žegarac).

Parameters:

- `points: number[]` — Flat array of coordinates [x0, y0, x1, y1, ...] (with z in 3D)
- `dimension: number` — Ambient dimension; 2 or 3 only (higher is out of scope)
- `neighborhoodSize: number` — k, the local PCA neighbourhood. Counts the point itself and is clamped to the number of points.
- `axesMode: EllipsoidAxesMode` — Tangent-to-normal semi-axis ratio q >= 1, or `'pca'` to take the semi-axes from the normalized local singular values
- `maxSimplexDimension: number` (optional, default `2`) — Maximum simplex dimension (default: 2)
- `maxFiltration: number` (optional) — Optional cutoff on the filtration value, in the same Rips-comparable units as the output. Omit for no cutoff.

Returns `ComplexResult` — The complex as typed arrays, in the documented order (value, dimension, colex).

Honesty: `WASM_HONESTY.md` § Implementation facts: **Ellipsoid complex**, **Ellipsoid solver**, **q = 1 equals Rips**

##### `computeEllipsoidCechComplex(points, dimension, neighborhoodSize, axesMode, maxSimplexDimension?, maxFiltration?)`

```typescript
computeEllipsoidCechComplex(points: number[], dimension: number, neighborhoodSize: number, axesMode: EllipsoidAxesMode, maxSimplexDimension: number = 2, maxFiltration?: number): ComplexResult
```

Compute the ellipsoidal Čech complex — a **true nerve** — from a point cloud (arXiv:2606.01548, Giunti-Hill-Ye).

Parameters:

- `points: number[]` — Flat array of coordinates [x0, y0, x1, y1, ...] (with z in 3D)
- `dimension: number` — Ambient dimension; 2 or 3 only (higher is out of scope)
- `neighborhoodSize: number` — k, the local PCA neighbourhood. Counts the point itself and is clamped to the number of points.
- `axesMode: EllipsoidAxesMode` — Tangent-to-normal semi-axis ratio q >= 1, or `'pca'` to take the semi-axes from the normalized local singular values
- `maxSimplexDimension: number` (optional, default `2`) — Maximum simplex dimension (default: 2)
- `maxFiltration: number` (optional) — Optional cutoff on the filtration value, in the same Rips-comparable units as the output. Omit for no cutoff.

Returns `ComplexResult` — The complex as typed arrays, in the documented order (value, dimension, colex).

Honesty: `WASM_HONESTY.md` § Implementation facts: **Ellipsoidal Čech complex**, **Ellipsoidal Čech solver**, **Ellipsoidal Čech: filtration monotonicity**, **Flat typed-array ABI**

##### `computeEllipsoidGeometry(points, dimension, neighborhoodSize, axesMode)`

```typescript
computeEllipsoidGeometry(points: number[], dimension: number, neighborhoodSize: number, axesMode: EllipsoidAxesMode): EllipsoidGeometry[]
```

Fitted ellipsoid geometry per input point, for renderers that want to draw the ellipsoids rather than the complex.

Parameters:

- `points: number[]` — Flat array of coordinates [x0, y0, x1, y1, ...]
- `dimension: number` — Ambient dimension; 2 or 3 only
- `neighborhoodSize: number` — k, the local PCA neighbourhood (counts the point)
- `axesMode: EllipsoidAxesMode` — Tangent-to-normal ratio q >= 1, or `'pca'`

Returns `EllipsoidGeometry[]`

Honesty: `WASM_HONESTY.md` § Implementation facts: **Ellipsoid complex**, **Ellipsoid oracles**

##### `computeWingComplex(points2d, q, theta, normalsOrK, maxSimplexDimension?, maxEps?)`

```typescript
computeWingComplex(points2d: number[], q: number, theta: number, normalsOrK: number[] | number, maxSimplexDimension: number = 3, maxEps: number = Number.POSITIVE_INFINITY): ComplexResult
```

Compute the 2D curvature-adaptive wing complex (flag / Rips-type, not a nerve), written from Weng–Zhao, AIMS Mathematics 11(1):785–809, 2026, doi:10.3934/math.2026034 (no reference implementation is available).

Parameters:

- `points2d: number[]` — Flat [x0, y0, x1, y1, ...] cloud (2D only)
- `q: number` — Spine half-length / wing-length in [0, 1]
- `theta: number` — Wing angle in (0, π/2]
- `normalsOrK: number[] | number` — Either a neighbourhood size k >= 2 (estimated osculating-circle normals) or a flat 2n array of unit normals (exact-sampling / fixture mode)
- `maxSimplexDimension: number` (optional, default `3`) — Maximum simplex dimension (default: 3)
- `maxEps: number` (optional, default `Number.POSITIVE_INFINITY`) — Omit edges with birth > maxEps (default: Infinity)

Returns `ComplexResult` — The complex as typed arrays, in the documented order (value, dimension, colex).

Honesty: `WASM_HONESTY.md` § Implementation facts: **Wing**

##### `computeWingGeometry(points2d, q, theta, normalsOrK)`

```typescript
computeWingGeometry(points2d: number[], q: number, theta: number, normalsOrK: number[] | number): WingGeometry[]
```

The wings `computeWingComplex` builds, for renderers that want to draw them rather than the complex.

Parameters:

- `points2d: number[]` — Flat [x0, y0, x1, y1, ...] cloud (2D only)
- `q: number` — Spine half-length / wing-length in [0, 1]
- `theta: number` — Wing angle in (0, π/2]
- `normalsOrK: number[] | number` — Either a neighbourhood size k >= 2 (estimated osculating-circle normals) or a flat 2n array of unit normals (exact-sampling / fixture mode)

Returns `WingGeometry[]`

Honesty: `WASM_HONESTY.md` § Implementation facts: **Wing**

##### `computeBoxFiltration(points, dimension, stepSize, alpha, maxSteps?, maxSimplexDimension?, includeBoxes?)`

```typescript
computeBoxFiltration(points: number[], dimension: number, stepSize: number, alpha: number, maxSteps?: number, maxSimplexDimension: number = 3, includeBoxes: boolean = false): BoxFiltrationResult
```

Compute the box filtration of a 2D or 3D point cloud: a genuine NERVE.

Parameters:

- `points: number[]` — Flat array of coordinates, `dimension` per point
- `dimension: number` — 2 or 3
- `stepSize: number` — π > 0: the growth increment AND the filtration grid
- `alpha: number` — Growth aggressiveness in [0, 1]. 0 never grows, leaving the discrete complex; 1 grows every box to its whole neighbourhood, which makes this the l∞ Rips filtration sampled on the grid. The paper's experiments use values around 0.5.
- `maxSteps: number` (optional) — Stop after this many steps. Omit to run to the paper's m, the first step whose neighbourhood covers the whole cloud — past which every box contains every point and nothing changes.
- `maxSimplexDimension: number` (optional, default `3`) — Cap the emitted simplex dimension (default 3)
- `includeBoxes: boolean` (optional, default `false`) — Also return every box at every step, for rendering the growth. Costs `(numSteps + 1) * numPoints` box records, so it is off by default.

Returns `BoxFiltrationResult` — The complex as typed arrays (the documented order), with `numSteps`, `stepSize`, `alpha`, `maxBirthStep`, `numEdges`, `diagnostics` and (opt-in) `boxes` beside them.

Honesty: `WASM_HONESTY.md` § Implementation facts: **Box filtration**, **Box filtration: quantization**, **Box filtration: what it accepts**

##### `computeEuclideanWitnessComplex(points, dimension, numLandmarks, maxAlphaSquare, maxSimplexDimension?)`

```typescript
computeEuclideanWitnessComplex(points: number[] | Float64Array, dimension: number, numLandmarks: number, maxAlphaSquare: number, maxSimplexDimension: number = 3): ComplexResult
```

Compute the Euclidean (weak) witness complex from a point cloud. Landmarks are chosen from the points by deterministic farthest-point sampling (not random); the same input always produces the same landmark set and complex.

Parameters:

- `points: number[] | Float64Array` — Flat array of coordinates [x0, y0, z0, x1, y1, z1, ...], a plain array or a Float64Array
- `dimension: number` — Spatial dimension (2 for 2D, 3 for 3D, etc.)
- `numLandmarks: number` — Number of landmarks to sample via farthest-point sampling
- `maxAlphaSquare: number` — Maximum squared relaxation (a squared length, the a above)
- `maxSimplexDimension: number` (optional, default `3`) — Maximum simplex dimension (default: 3)

Returns `ComplexResult`

Honesty: `WASM_HONESTY.md` § Implementation facts: **Witness**, **Flat typed-array ABI**

#### Persistent homology and persistence representations

Persistence of a complex you already hold as typed arrays (closed and monotone; pairs come back as a Float64Array `[dimension, birth, death] * m`), and the vectorisations built on top of a diagram (which take a Float64Array of pairs or `PersistencePair[]`).

##### `computePersistence(complex, coeffField?)`

```typescript
computePersistence(complex: ComplexLike, coeffField: number = 2): Float64Array
```

Persistent homology of a filtered simplicial complex given as typed arrays (`FlatSimplices`: what every builder returns, or `flatten()` of a `Simplex[]`).

Parameters:

- `complex: ComplexLike` — The complex, `{ vertices, offsets, filtrations }`.
- `coeffField: number` (optional, default `2`) — Prime coefficient field in [2, 46337] (default 2)

Returns `Float64Array` — Pairs as a Float64Array `[dimension, birth, death] * m`.

Honesty: `WASM_HONESTY.md` § Implementation facts: **Persistence of explicit complexes**, **Flat typed-array ABI**

##### `computeBettiNumbers(complex, filtrationValue, coeffField?)`

```typescript
computeBettiNumbers(complex: ComplexLike, filtrationValue: number, coeffField: number = 2): Uint32Array
```

Betti numbers of the subcomplex of the simplices valued `<= filtrationValue`: entry d is the number of d-dimensional classes alive there (born at or before the value, dying after it). One persistence computation, of that subcomplex (a prefix of the documented order). The complex is validated as by `computePersistence`.

Parameters:

- `complex: ComplexLike`
- `filtrationValue: number`
- `coeffField: number` (optional, default `2`)

Returns `Uint32Array` — A Uint32Array of length (top dimension of the subcomplex) + 1; empty when no simplex is valued `<= filtrationValue` (or the complex is empty).

Honesty: `WASM_HONESTY.md` § Implementation facts: **Betti numbers and curves**, **Persistence of explicit complexes**

##### `computeBettiCurve(complex, filtrationValues, coeffField?)`

```typescript
computeBettiCurve(complex: ComplexLike, filtrationValues: number[] | Float64Array, coeffField: number = 2): Uint32Array[]
```

Betti curves: for every dimension d from 0 to the top dimension of the complex, the Betti number at each grid value t (the number of d-classes born at or before t and dying after it). One persistence computation of the whole complex, then each curve is read off the sorted births and deaths by binary search: O((pairs + grid) log pairs). The complex is validated as by `computePersistence`; the grid may be in any order.

Parameters:

- `complex: ComplexLike` — The complex, `{ vertices, offsets, filtrations }`.
- `filtrationValues: number[] | Float64Array` — The grid (a plain array or a Float64Array; no NaN).
- `coeffField: number` (optional, default `2`) — Prime coefficient field in [2, 46337] (default 2)

Returns `Uint32Array[]` — One Uint32Array per dimension, `curves[d][i]` the Betti number of dimension d at `filtrationValues[i]` (views on one buffer).

Honesty: `WASM_HONESTY.md` § Implementation facts: **Betti numbers and curves**, **Persistence of explicit complexes**

##### `computePersistenceLandscape(diagram, level, evaluationPoints)`

```typescript
computePersistenceLandscape(diagram: Diagram, level: number, evaluationPoints: number[]): number[]
```

Compute persistence landscape function values

Parameters:

- `diagram: Diagram` — - Persistence pairs: a Float64Array [dimension, birth, death] * m or PersistencePair[]
- `level: number` — - Landscape level (1 = first/largest landscape, 2 = second, etc.)
- `evaluationPoints: number[]` — - Points at which to evaluate the landscape function (finite, any order; not modified)

Returns `number[]` — Array of landscape function values at evaluation points, in their order

##### `computePersistenceImage(diagram, resolution, bounds, sigma?, weightPower?)`

```typescript
computePersistenceImage(diagram: Diagram, resolution: number | [number, number], bounds: 'auto' | { birthMin: number; birthMax: number; persMin: number; persMax: number }, sigma: number = 0.1, weightPower: number = 1.0): { image: number[]; width: number; height: number; bounds: { birthMin: number; birthMax: number; persMin: number; persMax: number } }
```

Compute persistence image representation

Parameters:

- `diagram: Diagram` — - Persistence pairs: a Float64Array [dimension, birth, death] * m or PersistencePair[]
- `resolution: number | [number, number]` — - Image resolution as [width, height] or single number for square
- `bounds: 'auto' | { birthMin: number; birthMax: number; persMin: number; persMax: number }` — - Grid bounds as {birthMin, birthMax, persMin, persMax} or 'auto'
- `sigma: number` (optional, default `0.1`) — - Gaussian kernel bandwidth (default: 0.1)
- `weightPower: number` (optional, default `1.0`) — - Weighting function exponent: w(p) = p^weightPower (default: 1.0)

Returns `{ image: number[]; width: number; height: number; bounds: { birthMin: number; birthMax: number; persMin: number; persMax: number } }` — Object with {image: number[], width: number, height: number, bounds}

#### Rips

`computeRipsComplex*` build the complex in the Rust core by clique enumeration (GUDHI `Rips_complex` simplices and values, no simplex tree), as typed arrays. `computeRipsPersistence*` compute the diagram directly, without a complex, with the same core; the values are GUDHI's. `computeRipsPersistenceWithRepresentatives*` (Rust core) return the same pairs plus a representative cycle (finite pairs) or cocycle (every pair) per pair, as typed arrays (`RipsRepresentatives`; `materialize()` gives the objects).

##### `computeRipsComplex(points, dimension, maxEdgeLength, maxSimplexDimension?)`

```typescript
computeRipsComplex(points: number[] | Float64Array, dimension: number, maxEdgeLength: number, maxSimplexDimension: number = 3): ComplexResult
```

The Vietoris–Rips complex of a point cloud, as typed arrays: every point a vertex at 0, every pair at distance `<= maxEdgeLength` an edge at that distance, every clique of up to `maxSimplexDimension + 1` points a simplex at its longest edge. Built by the Rust core (clique enumeration over a sorted neighbour graph, no simplex tree): GUDHI's `Rips_complex` simplices, value for value (distances in GUDHI's order, every bit), in the documented order (value, dimension, colex; see src/flat_abi.ts). Complexes above 2^25 simplices are refused ("input too large").

Parameters:

- `points: number[] | Float64Array` — Row-major coordinates, `dimension` per point (a plain array or a Float64Array).
- `dimension: number` — Coordinates per point, a positive integer.
- `maxEdgeLength: number` — Largest edge kept, `> 0` (`Infinity` keeps every pair).
- `maxSimplexDimension: number` (optional, default `3`) — Largest simplex dimension, a non-negative integer (default 3).

Returns `ComplexResult`

Honesty: `WASM_HONESTY.md` § Implementation facts: **Rips**, **Emission order**

##### `computeRipsComplexFromDistanceMatrix(distanceMatrix, numPoints, maxEdgeLength, maxSimplexDimension?)`

```typescript
computeRipsComplexFromDistanceMatrix(distanceMatrix: number[] | Float64Array, numPoints: number, maxEdgeLength: number, maxSimplexDimension: number = 3): ComplexResult
```

The Vietoris–Rips complex of a dense row-major `numPoints x numPoints` distance matrix, as typed arrays, by the Rust core. Only the strict lower triangle is read (`distanceMatrix[i * numPoints + j]`, `i > j`), as GUDHI's `Rips_complex` reads it; an entry `<= maxEdgeLength` is an edge at that value (an `Infinity` entry too, under an `Infinity` threshold, as in GUDHI). Entries must not be NaN or negative. Same order and limits as `computeRipsComplex`.

Parameters:

- `distanceMatrix: number[] | Float64Array` — Row-major distances (a plain array or a Float64Array).
- `numPoints: number` — Number of points, a positive integer.
- `maxEdgeLength: number` — Largest edge kept, `> 0` (`Infinity` keeps every pair).
- `maxSimplexDimension: number` (optional, default `3`) — Largest simplex dimension, a non-negative integer (default 3).

Returns `ComplexResult`

Honesty: `WASM_HONESTY.md` § Implementation facts: **Rips**, **Emission order**

##### `computeRipsPersistence(points, dimension, maxDim, threshold?, modulus?)`

```typescript
computeRipsPersistence(points: number[] | Float64Array, dimension: number, maxDim: number, threshold: number = Number.POSITIVE_INFINITY, modulus: number = 2): Float64Array
```

Vietoris–Rips persistence of a point cloud: the pairs of H_0 to H_maxDim, computed by the Rust core inside this module, without building a simplex tree.

Parameters:

- `points: number[] | Float64Array` — Row-major coordinates, `dimension` per point (a plain array or a Float64Array, which is read without a copy on the JS side).
- `dimension: number` — Coordinates per point.
- `maxDim: number` — Largest homology dimension, an integer in [0, 9].
- `threshold: number` (optional, default `Number.POSITIVE_INFINITY`) — Diameter cutoff, `>= 0`, or `Infinity` (default).
- `modulus: number` (optional, default `2`) — Prime coefficient field, in [2, 46337] (default 2).

Returns `Float64Array`

Honesty: `WASM_HONESTY.md` § Implementation facts: **Rips**, **Rust core**, **Rust core: limits**

##### `computeRipsPersistenceFromDistanceMatrix(distanceMatrix, numPoints, maxDim, threshold?, modulus?)`

```typescript
computeRipsPersistenceFromDistanceMatrix(distanceMatrix: number[] | Float64Array, numPoints: number, maxDim: number, threshold: number = Number.POSITIVE_INFINITY, modulus: number = 2): Float64Array
```

Vietoris–Rips persistence of a dense row-major `numPoints x numPoints` distance matrix, by the Rust core. Only the strict lower triangle is read (as GUDHI's `Rips_complex` reads it); `Infinity` entries are absent edges; distances must be non-negative. See `computeRipsPersistence` for `maxDim`, `threshold`, `modulus` and the result.

Parameters:

- `distanceMatrix: number[] | Float64Array`
- `numPoints: number`
- `maxDim: number`
- `threshold: number` (optional, default `Number.POSITIVE_INFINITY`)
- `modulus: number` (optional, default `2`)

Returns `Float64Array`

Honesty: `WASM_HONESTY.md` § Implementation facts: **Rips**, **Rust core**, **Rust core: limits**

##### `computeRipsPersistenceWithRepresentatives(points, dimension, maxDim, threshold?, modulus?, options?)`

```typescript
computeRipsPersistenceWithRepresentatives(points: number[] | Float64Array, dimension: number, maxDim: number, threshold: number = Number.POSITIVE_INFINITY, modulus: number = 2, options: RipsRepresentativesOptions = {}): RipsRepresentatives
```

Vietoris–Rips persistence with a representative for every pair of the requested dimensions, computed by the Rust core inside this module.

Parameters:

- `points: number[] | Float64Array` — Row-major coordinates, `dimension` per point (a plain array or a Float64Array).
- `dimension: number` — Coordinates per point.
- `maxDim: number` — Largest homology dimension, an integer in [0, 9].
- `threshold: number` (optional, default `Number.POSITIVE_INFINITY`) — Diameter cutoff, `>= 0`, or `Infinity` (default: the enclosing radius, no pair lost).
- `modulus: number` (optional, default `2`) — Prime coefficient field, in [2, 46337] (default 2).
- `options: RipsRepresentativesOptions` (optional, default `{}`) — `{ kind: 'cycles' | 'cocycles', dimensions?: number[] }`; `dimensions` defaults to `0..maxDim` and `[]` returns the diagram alone.

Returns `RipsRepresentatives` — `RipsRepresentatives`: the pairs as a Float64Array `[dimension, birth, death] * m` and the representatives as typed arrays (`materialize(result)` gives the `RipsRepresentative[]`, `materialize(result.pairs)` the pairs).

Honesty: `WASM_HONESTY.md` § Implementation facts: **Rips**, **Rips representatives**

##### `computeRipsPersistenceWithRepresentativesFromDistanceMatrix(distanceMatrix, numPoints, maxDim, threshold?, modulus?, options?)`

```typescript
computeRipsPersistenceWithRepresentativesFromDistanceMatrix(distanceMatrix: number[] | Float64Array, numPoints: number, maxDim: number, threshold: number = Number.POSITIVE_INFINITY, modulus: number = 2, options: RipsRepresentativesOptions = {}): RipsRepresentatives
```

`computeRipsPersistenceWithRepresentatives` for a dense row-major `numPoints x numPoints` distance matrix: only the strict lower triangle is read, `Infinity` entries are absent edges, distances must be non-negative (as `computeRipsPersistenceFromDistanceMatrix`).

Parameters:

- `distanceMatrix: number[] | Float64Array`
- `numPoints: number`
- `maxDim: number`
- `threshold: number` (optional, default `Number.POSITIVE_INFINITY`)
- `modulus: number` (optional, default `2`)
- `options: RipsRepresentativesOptions` (optional, default `{}`)

Returns `RipsRepresentatives`

Honesty: `WASM_HONESTY.md` § Implementation facts: **Rips**, **Rips representatives**

#### Alpha complexes

Weighted alpha complex over the Geogram kernel, and the planar coupled alpha complex of a two-colour cloud. Filtration values are squared radii. For the weighted alpha complex and its persistence in one call, use `computeWeightedAlphaPipeline` below.

##### `computeWeightedAlphaComplex(points, maxSquaredRadius?)`

```typescript
computeWeightedAlphaComplex(points: Point3D[] | Float64Array, maxSquaredRadius?: number): ComplexResult
```

The weighted alpha complex of 3D points with weights, as typed arrays.

Parameters:

- `points: Point3D[] | Float64Array` — Weighted 3D points, as `Point3D[]` or as a Float64Array `[x, y, z, weight] * n` (read without a per-point copy).
- `maxSquaredRadius: number` (optional) — Drop simplices born after this squared radius. Omit for no bound; a supplied value must be positive. The alpha filtration is monotone, so dropping simplices above the bound never requires dropping a simplex below it — the result is still a valid filtered complex, just truncated.

Returns `ComplexResult`

Honesty: `WASM_HONESTY.md` § Implementation facts: **Alpha**, **Alpha cutoff**, **Geometry provenance**

##### `computeCoupledAlphaComplex2D(points, colors, maxSquaredRadius?, maxSimplexDimension?)`

```typescript
computeCoupledAlphaComplex2D(points: number[] | Float64Array, colors: ArrayLike<number>, maxSquaredRadius?: number, maxSimplexDimension: number = 3): ComplexResult
```

The coupled alpha complex of a planar two-colour point cloud, as typed arrays: the nerve of the sets `B(p, r) ∩ Vor(p, points of p's colour)` (closed balls cut by each colour's own Voronoi cells; Reani and Bobrowski, "A Coupled Alpha Complex", Definition 3.1). A simplex is born at the smallest squared radius at which its vertices' sets meet. Colour 0 marks the survivors and colour 1 the deleted points: the simplices whose vertices all have colour 0 form the ordinary alpha complex of the survivors, with that complex's values up to rounding (restricting the alpha complex of the whole cloud does not give it), and the whole complex has, at every radius, the homotopy type of the union of all the balls. The inclusion of the first into the second models the inclusion of the survivors' offset into the whole cloud's, so the two rows of a commutative ladder come from one call. See docs/COUPLED_ALPHA_2D.md.

Parameters:

- `points: number[] | Float64Array` — Flat planar coordinates [x0, y0, x1, y1, ...], unweighted (a plain array or a Float64Array).
- `colors: ArrayLike<number>` — One colour per point, each exactly 0 (survivor) or 1 (deleted).
- `maxSquaredRadius: number` (optional) — Inclusive cutoff on the squared radius. Omit (or pass Infinity) for no bound; 0 is a real cutoff, keeping the vertices and the simplices of coincident points.
- `maxSimplexDimension: number` (optional, default `3`) — Largest simplex dimension, an integer 0 to 3 (default 3).

Returns `ComplexResult`

Honesty: `WASM_HONESTY.md` § Implementation facts: **Coupled alpha**, **Flat typed-array ABI**

#### Cubical complexes

`dimensions[0]` is the fastest-varying axis: `[width, height]` for a row-major image, `[width, height, depth]` for a row-major volume. The cells come from the Rust core as typed arrays in bitmap order (GUDHI's numbering). Persistence of 2D and 3D grids runs the Rust core; other dimensions run the package's reducer on the Rust core's cells.

##### `computeCubicalComplex(dimensions, data)`

```typescript
computeCubicalComplex(dimensions: number[], data: number[] | Float64Array): CubicalCells
```

Every cell of the cubical complex of a grid, T-construction (each value on a top-dimensional cell; every lower cell at the smallest value of the top cells containing it, smallest in the IEEE total order, so -0 where those carry both -0 and +0), as typed arrays, by the Rust core, in bitmap order (value with -0 equal to +0, then dimension, then bitmap position): the cells, values and order of GUDHI's `Bitmap_cubical_complex`, which uses the same numbering, except that GUDHI could leave +0 on such a cell.

Parameters:

- `dimensions: number[]` — - Grid extents, fastest-varying axis first (e.g. [width, height] for a row-major 2D image)
- `data: number[] | Float64Array` — - Filtration values in row-major order (a plain array or a Float64Array)

Returns `CubicalCells` — `{ shape, cells, dimensions, filtrations }`

Honesty: `WASM_HONESTY.md` § Implementation facts: **Cubical cells**, **Cubical axis order**

##### `computeCubicalComplex2D(imageData, width, height)`

```typescript
computeCubicalComplex2D(imageData: number[] | Float64Array, width: number, height: number): CubicalCells
```

The cubical complex of a 2D image: `computeCubicalComplex([width, height], imageData)`.

Parameters:

- `imageData: number[] | Float64Array` — - Pixel values (row-major, x fastest), a plain array or a Float64Array
- `width: number` — - Image width (columns)
- `height: number` — - Image height (rows)

Returns `CubicalCells`

Honesty: `WASM_HONESTY.md` § Implementation facts: **Cubical cells**, **Cubical axis order**

##### `computeCubicalComplex3D(volumeData, width, height, depth)`

```typescript
computeCubicalComplex3D(volumeData: number[] | Float64Array, width: number, height: number, depth: number): CubicalCells
```

The cubical complex of a 3D volume: `computeCubicalComplex([width, height, depth], volumeData)`.

Parameters:

- `volumeData: number[] | Float64Array` — - Voxel values (row-major, x fastest), a plain array or a Float64Array
- `width: number` — - Volume width
- `height: number` — - Volume height
- `depth: number` — - Volume depth

Returns `CubicalCells`

Honesty: `WASM_HONESTY.md` § Implementation facts: **Cubical cells**, **Cubical axis order**

##### `computeCubicalPersistence(dimensions, data, coeffField?)`

```typescript
computeCubicalPersistence(dimensions: number[], data: number[] | Float64Array, coeffField: number = 2): Float64Array
```

Persistent homology of a grid, T-construction: each value sits on a top-dimensional cell (pixel, voxel) and every lower cell enters at the smallest value among its cofaces (what GUDHI calls `top_dimensional_cells`).

Parameters:

- `dimensions: number[]` — - Grid extents, fastest-varying axis first
- `data: number[] | Float64Array` — - Filtration values (row-major), a plain array or a Float64Array
- `coeffField: number` (optional, default `2`) — - Prime coefficient field in [2, 46337] (default 2)

Returns `Float64Array` — Pairs as a Float64Array `[dimension, birth, death] * m`.

Honesty: `WASM_HONESTY.md` § Implementation facts: **Cubical axis order**, **Rust core**, **Rust core: limits**

##### `computeCubicalPersistence2D(imageData, width, height)`

```typescript
computeCubicalPersistence2D(imageData: number[] | Float64Array, width: number, height: number): Float64Array
```

Persistent homology of a 2D image, T-construction: `computeCubicalPersistence([width, height], imageData)`.

Parameters:

- `imageData: number[] | Float64Array` — - Pixel values (row-major), a plain array or a Float64Array
- `width: number` — - Image width (columns; the fastest-varying axis)
- `height: number` — - Image height (rows)

Returns `Float64Array`

Honesty: `WASM_HONESTY.md` § Implementation facts: **Cubical axis order**, **Rust core**, **Rust core: limits**

##### `computeCubicalPersistenceFromVertices2D(vertexData, width, height)`

```typescript
computeCubicalPersistenceFromVertices2D(vertexData: number[] | Float64Array, width: number, height: number): Float64Array
```

Persistent homology of a 2D vertex lower star (V-construction): each value sits on a grid vertex and every cell enters at the largest value among its vertices. Computed by the Rust core (union-find on the primal grid for H0, on the planar dual for H1). Zero-length intervals are omitted; the diagram does not depend on the coefficient field.

Parameters:

- `vertexData: number[] | Float64Array` — Row-major vertex values, with `width * height` entries
- `width: number` — Number of grid vertices per row
- `height: number` — Number of grid vertices per column

Returns `Float64Array`

Honesty: `WASM_HONESTY.md` § Implementation facts: **Cubical axis order**, **Rust core**, **Rust core: limits**

#### Zigzag persistence

One engine: the FastZigzag conversion to an ordinary filtration of a cone, reduced by persistent cohomology (Z/2 only, no representative cycles). Input that is not a zigzag of cell complexes is refused.

##### `computeZigzagPersistence(operations)`

```typescript
computeZigzagPersistence(operations: ZigzagOperation[]): ZigzagPersistenceResult
```

Zigzag persistence of a sequence of insertions and removals of cells.

Parameters:

- `operations: ZigzagOperation[]` — - Array of ZigzagOperation objects describing the sequence

Returns `ZigzagPersistenceResult` — ZigzagPersistenceResult with bars indexed by operation number

Honesty: `WASM_HONESTY.md` § Implementation facts: **Zigzag engine**, **Zigzag JSON**

##### `computeFilteredZigzagPersistence(operations)`

```typescript
computeFilteredZigzagPersistence(operations: ZigzagOperation[]): FilteredZigzagPersistenceResult
```

Filtered zigzag persistence: the bars of `computeZigzagPersistence` with each endpoint replaced by the filtration value the caller gave the operation (copied through, never arithmetic on it), `Infinity` for a bar alive after the last operation. The filtration values must be monotone (all non-decreasing or all non-increasing; on non-increasing values the endpoints are swapped so that birth <= death) and not NaN, or the call is refused. A bar between two operations of one value has length zero and is dropped.

Parameters:

- `operations: ZigzagOperation[]` — - Array of ZigzagOperation objects with filtration values

Returns `FilteredZigzagPersistenceResult` — FilteredZigzagPersistenceResult with bars indexed by filtration value

Honesty: `WASM_HONESTY.md` § Implementation facts: **Zigzag engine**, **Zigzag JSON**

#### k-fold cover (multicover)

Exact order-k Delaunay nerve, 3D unweighted points only.

##### `computeKFoldCoverComplex(points, k, maxSquaredRadius?, maxSimplexDimension?)`

```typescript
computeKFoldCoverComplex(points: number[] | Float64Array, k: number, maxSquaredRadius?: number, maxSimplexDimension: number = 3): KFoldCoverResult
```

Compute the k-fold cover (multicover) complex of a 3D point cloud: the order-k Delaunay mosaic filtered by the squared radius function.

Parameters:

- `points: number[] | Float64Array` — Flat array of coordinates [x0, y0, z0, x1, y1, z1, ...]
- `k: number` — Cover multiplicity, k >= 1 (needs at least k + 3 points)
- `maxSquaredRadius: number` (optional) — Drop simplices born after this squared radius. Omit for no bound; a supplied value must be positive. Cost grows quickly with k, so bounding this is the usual way to keep a browser call cheap.
- `maxSimplexDimension: number` (optional, default `3`) — Cap the emitted dimension (default 3, the mosaic's own dimension)

Returns `KFoldCoverResult`

Honesty: `WASM_HONESTY.md` § Implementation facts: **k-fold cover**, **k-fold cover degeneracy**, **k-fold cover: what it refuses**

#### Volume-optimal cycles

Inverse persistent homology: given a pair, the cycle that bounds the smallest volume. Merge-tree path only — (n-1)-homology on convex triangulations in R^n. The complex goes in as typed arrays (as a builder returns it; `flatten()` a `Simplex[]`) and the cycles come back as typed arrays (`VolumeOptimalCycles`; `materialize()` gives the objects).

##### `computeVolumeOptimalCycle(complex, ambientDim, birth, death)`

```typescript
computeVolumeOptimalCycle(complex: ComplexLike, ambientDim: number, birth: number, death: number): VolumeOptimalCycles
```

Experimental: volume-optimal cycle for one finite (ambientDim − 1) persistence pair via the merge-tree / Alexander-duality path (Obayashi 2018 §5, arXiv:1712.05103). Clean-room MIT implementation — no HomCloud code.

Parameters:

- `complex: ComplexLike` — The complex, `{ vertices, offsets, filtrations }`
- `ambientDim: number` — Ambient dimension n (homology dimension is n − 1)
- `birth: number` — Target birth filtration value
- `death: number` — Target death filtration value (must be finite)

Returns `VolumeOptimalCycles` — One result as `VolumeOptimalCycles` typed arrays: the pair's cycle, or the target echoed with `found[0] === 0` (`materialize(result)[0]` is the `VolumeOptimalCycleResult`).

Honesty: `WASM_HONESTY.md` § Implementation facts: **Volume-optimal cycles**

##### `computeVolumeOptimalCyclesMergeTree(complex, ambientDim)`

```typescript
computeVolumeOptimalCyclesMergeTree(complex: ComplexLike, ambientDim: number): VolumeOptimalCycles
```

Experimental: all finite (ambientDim − 1) volume-optimal cycles from the merge-tree (Obayashi 2018 Algorithm 3), sorted by (birth, death), as `VolumeOptimalCycles` typed arrays (`materialize()` gives the `VolumeOptimalCycleResult[]`). Takes the complex as computeVolumeOptimalCycle does; an empty complex has no cycle.

Parameters:

- `complex: ComplexLike`
- `ambientDim: number`

Returns `VolumeOptimalCycles`

Honesty: `WASM_HONESTY.md` § Implementation facts: **Volume-optimal cycles**

#### Distances between diagrams

Exact distances, by the Rust core: the bottleneck distance (augmenting paths over a k-d tree) and the q-Wasserstein distance (network simplex on the diagonal-augmented transport problem). The `*Greedy` methods are the older one-sided approximation and are not optimal transport.

##### `computeBottleneckDistance(pairs1, pairs2)`

```typescript
computeBottleneckDistance(pairs1: Diagram, pairs2: Diagram): number
```

Bottleneck distance between two persistence diagrams: the smallest `r` such that the points can be matched with every matched pair within `r` in the L-infinity norm and every unmatched point within `r` of the diagonal. Exact (one of the candidate values, found by augmenting paths over a k-d tree), computed by the Rust core.

Parameters:

- `pairs1: Diagram`
- `pairs2: Diagram`

Returns `number`

Honesty: `WASM_HONESTY.md` § Implementation facts: **Bottleneck**

##### `computeBottleneckDistanceForDimension(pairs1, pairs2, dimension)`

```typescript
computeBottleneckDistanceForDimension(pairs1: Diagram, pairs2: Diagram, dimension: number): number
```

Bottleneck distance between the pairs of one homology dimension of each diagram (pairs of other dimensions are checked, then ignored). See `computeBottleneckDistance`.

Parameters:

- `pairs1: Diagram`
- `pairs2: Diagram`
- `dimension: number`

Returns `number`

Honesty: `WASM_HONESTY.md` § Implementation facts: **Bottleneck**

##### `computeWassersteinDistance(pairs1, pairs2, q?)`

```typescript
computeWassersteinDistance(pairs1: Diagram, pairs2: Diagram, q: number = 2): number
```

q-Wasserstein distance between two persistence diagrams, exact: `W_q` is the q-th root of the smallest total cost of a matching, where a matched pair costs its L-infinity distance to the power q and an unmatched point its L-infinity distance to the diagonal to the power q. Solved as a transport problem with the diagonal as one extra node on each side, by the network simplex of the Rust core; `q = Infinity` is the bottleneck distance.

Parameters:

- `pairs1: Diagram`
- `pairs2: Diagram`
- `q: number` (optional, default `2`) — Wasserstein exponent, at least 1 (default 2); `Infinity` for the bottleneck distance

Returns `number`

Honesty: `WASM_HONESTY.md` § Implementation facts: **Wasserstein**, **Wasserstein: size limit**

##### `computeWassersteinDistanceForDimension(pairs1, pairs2, dimension, q?)`

```typescript
computeWassersteinDistanceForDimension(pairs1: Diagram, pairs2: Diagram, dimension: number, q: number = 2): number
```

q-Wasserstein distance between the pairs of one homology dimension of each diagram (pairs of other dimensions are checked, then ignored). See `computeWassersteinDistance`.

Parameters:

- `pairs1: Diagram`
- `pairs2: Diagram`
- `dimension: number`
- `q: number` (optional, default `2`)

Returns `number`

Honesty: `WASM_HONESTY.md` § Implementation facts: **Wasserstein**, **Wasserstein: size limit**

##### `computeWassersteinDistanceGreedy(diagram1, diagram2, q?)`

```typescript
computeWassersteinDistanceGreedy(diagram1: Diagram, diagram2: Diagram, q: number = 2): number
```

Compute the retained greedy q-Wasserstein approximation. This is not optimal transport. For q = Infinity it delegates to exact bottleneck distance.

Parameters:

- `diagram1: Diagram`
- `diagram2: Diagram`
- `q: number` (optional, default `2`)

Returns `number`

Honesty: `WASM_HONESTY.md` § Implementation facts: **Wasserstein**

##### `computeWassersteinDistanceForDimensionGreedy(diagram1, diagram2, dimension, q?)`

```typescript
computeWassersteinDistanceForDimensionGreedy(diagram1: Diagram, diagram2: Diagram, dimension: number, q: number = 2): number
```

Compute the retained greedy q-Wasserstein approximation after filtering both diagrams to one homology dimension. This is not optimal transport.

Parameters:

- `diagram1: Diagram`
- `diagram2: Diagram`
- `dimension: number`
- `q: number` (optional, default `2`)

Returns `number`

Honesty: `WASM_HONESTY.md` § Implementation facts: **Wasserstein**

#### Fused build + persistence, and complex handles

The same complexes and pairs as the builders and `computePersistence` (one exception: for points in dimension 1 to 3 `computeCechPipeline` and `buildCechComplexHandle` hold the Delaunay–Čech complex, whose diagram is the Čech diagram). `compute*Pipeline` builds the complex and its persistence in one call (`{ pairs, complex, extras }`) and copies the complex out only with `{ withSimplices: true }`. `build*Handle` keeps the complex in wasm until `dispose()`; the wasm heap is invisible to the JS collector, so dispose (or `using`) is the contract and the finalizer is only a net.

##### `computeRipsPipeline(points, dimension, maxEdgeLength, maxSimplexDimension?, coeffField?, options?)`

```typescript
computeRipsPipeline(points: number[] | Float64Array, dimension: number, maxEdgeLength: number, maxSimplexDimension: number = 3, coeffField: number = 2, options: PipelineOptions = {}): PipelineResult
```

`computeRipsComplex` + `computePersistence` in one wasm call, on the builder's own complex: the same pairs, in the same order, without the complex crossing the boundary (it is copied out only with `{ withSimplices: true }`).

Parameters:

- `points: number[] | Float64Array`
- `dimension: number`
- `maxEdgeLength: number`
- `maxSimplexDimension: number` (optional, default `3`)
- `coeffField: number` (optional, default `2`)
- `options: PipelineOptions` (optional, default `{}`)

Returns `PipelineResult`

Honesty: `WASM_HONESTY.md` § Implementation facts: **Rips**, **Flat typed-array ABI**

##### `buildRipsComplexHandle(points, dimension, maxEdgeLength, maxSimplexDimension?)`

```typescript
buildRipsComplexHandle(points: number[] | Float64Array, dimension: number, maxEdgeLength: number, maxSimplexDimension: number = 3): ComplexHandle
```

Build the `computeRipsComplex` complex and keep it inside wasm. Call `dispose()` (or `using`) when done: the complex lives in the wasm heap, which the JS collector does not see. The documented order and the facets are computed on the first `persistence()` or `simplices()`.

Parameters:

- `points: number[] | Float64Array`
- `dimension: number`
- `maxEdgeLength: number`
- `maxSimplexDimension: number` (optional, default `3`)

Returns `ComplexHandle`

Honesty: `WASM_HONESTY.md` § Implementation facts: **Rips**, **Flat typed-array ABI**

##### `computeWeightedAlphaPipeline(points, maxSquaredRadius?, coeffField?, options?)`

```typescript
computeWeightedAlphaPipeline(points: Point3D[] | Float64Array, maxSquaredRadius?: number, coeffField: number = 2, options: PipelineOptions = {}): PipelineResult
```

`computeWeightedAlphaComplex` + persistence in one wasm call, on the builder's own complex (the reducer runs in the builder's order, so the pairs are those of `computePersistence` on its output, possibly in another order). The complex is copied out only with `{ withSimplices: true }`.

Parameters:

- `points: Point3D[] | Float64Array`
- `maxSquaredRadius: number` (optional)
- `coeffField: number` (optional, default `2`)
- `options: PipelineOptions` (optional, default `{}`)

Returns `PipelineResult`

Honesty: `WASM_HONESTY.md` § Implementation facts: **Alpha**, **Flat typed-array ABI**

##### `buildWeightedAlphaComplexHandle(points, maxSquaredRadius?)`

```typescript
buildWeightedAlphaComplexHandle(points: Point3D[] | Float64Array, maxSquaredRadius?: number): ComplexHandle
```

Build the `computeWeightedAlphaComplex` complex and keep it inside wasm. Call `dispose()` (or `using`) when done.

Parameters:

- `points: Point3D[] | Float64Array`
- `maxSquaredRadius: number` (optional)

Returns `ComplexHandle`

Honesty: `WASM_HONESTY.md` § Implementation facts: **Alpha**, **Flat typed-array ABI**

##### `computeCechPipeline(points, dimension, maxRadius, maxSimplexDimension?, coeffField?, options?)`

```typescript
computeCechPipeline(points: number[] | Float64Array, dimension: number, maxRadius: number, maxSimplexDimension: number = 3, coeffField: number = 2, options: PipelineOptions = {}): PipelineResult
```

Persistence of the Čech complex in one wasm call. For points in dimension 1 to 3 it is computed on the Delaunay–Čech complex, whose diagram is the Čech diagram (`computeDelaunayCechPipeline`; `{ withSimplices: true }` returns that complex); above dimension 3 on the full Čech complex (`computeCechComplex`), each face lowered to its smallest coface first, so the one-ulp facet/coface inversions that builder can emit (which `computePersistence` refuses) are reduced as GUDHI's `insert_simplex_and_subfaces` reads them (see WASM_HONESTY.md).

Parameters:

- `points: number[] | Float64Array`
- `dimension: number`
- `maxRadius: number`
- `maxSimplexDimension: number` (optional, default `3`)
- `coeffField: number` (optional, default `2`)
- `options: PipelineOptions` (optional, default `{}`)

Returns `PipelineResult`

Honesty: `WASM_HONESTY.md` § Implementation facts: **Delaunay–Čech**, **Geometry provenance**, **Čech: filtration monotonicity**, **Flat typed-array ABI**

##### `buildCechComplexHandle(points, dimension, maxRadius, maxSimplexDimension?)`

```typescript
buildCechComplexHandle(points: number[] | Float64Array, dimension: number, maxRadius: number, maxSimplexDimension: number = 3): ComplexHandle
```

Build the complex `computeCechPipeline` computes on and keep it inside wasm: the Delaunay–Čech complex for points in dimension 1 to 3, the full Čech complex above. Call `dispose()` (or `using`) when done.

Parameters:

- `points: number[] | Float64Array`
- `dimension: number`
- `maxRadius: number`
- `maxSimplexDimension: number` (optional, default `3`)

Returns `ComplexHandle`

Honesty: `WASM_HONESTY.md` § Implementation facts: **Delaunay–Čech**, **Geometry provenance**, **Čech: filtration monotonicity**, **Flat typed-array ABI**

##### `computeDelaunayCechPipeline(points, dimension, maxRadius, maxSimplexDimension?, coeffField?, options?)`

```typescript
computeDelaunayCechPipeline(points: number[] | Float64Array, dimension: number, maxRadius: number, maxSimplexDimension: number = 3, coeffField: number = 2, options: PipelineOptions = {}): PipelineResult
```

`computeDelaunayCechComplex` + `computePersistence` in one wasm call: the Čech diagram of points in dimension 1 to 3. The complex is copied out only with `{ withSimplices: true }`.

Parameters:

- `points: number[] | Float64Array`
- `dimension: number`
- `maxRadius: number`
- `maxSimplexDimension: number` (optional, default `3`)
- `coeffField: number` (optional, default `2`)
- `options: PipelineOptions` (optional, default `{}`)

Returns `PipelineResult`

Honesty: `WASM_HONESTY.md` § Implementation facts: **Delaunay–Čech**, **Flat typed-array ABI**

##### `buildDelaunayCechComplexHandle(points, dimension, maxRadius, maxSimplexDimension?)`

```typescript
buildDelaunayCechComplexHandle(points: number[] | Float64Array, dimension: number, maxRadius: number, maxSimplexDimension: number = 3): ComplexHandle
```

Build the `computeDelaunayCechComplex` complex and keep it inside wasm. Call `dispose()` (or `using`) when done.

Parameters:

- `points: number[] | Float64Array`
- `dimension: number`
- `maxRadius: number`
- `maxSimplexDimension: number` (optional, default `3`)

Returns `ComplexHandle`

Honesty: `WASM_HONESTY.md` § Implementation facts: **Delaunay–Čech**, **Flat typed-array ABI**

##### `computeEllipsoidRipsPipeline(points, dimension, neighborhoodSize, axesMode, maxSimplexDimension?, maxFiltration?, coeffField?, options?)`

```typescript
computeEllipsoidRipsPipeline(points: number[], dimension: number, neighborhoodSize: number, axesMode: EllipsoidAxesMode, maxSimplexDimension: number = 2, maxFiltration?: number, coeffField: number = 2, options: PipelineOptions = {}): PipelineResult
```

`computeEllipsoidRipsComplex` + `computePersistence` in one wasm call. The complex is copied out only with `{ withSimplices: true }`.

Parameters:

- `points: number[]`
- `dimension: number`
- `neighborhoodSize: number`
- `axesMode: EllipsoidAxesMode`
- `maxSimplexDimension: number` (optional, default `2`)
- `maxFiltration: number` (optional)
- `coeffField: number` (optional, default `2`)
- `options: PipelineOptions` (optional, default `{}`)

Returns `PipelineResult`

Honesty: `WASM_HONESTY.md` § Implementation facts: **Ellipsoid complex**, **Flat typed-array ABI**

##### `buildEllipsoidRipsComplexHandle(points, dimension, neighborhoodSize, axesMode, maxSimplexDimension?, maxFiltration?)`

```typescript
buildEllipsoidRipsComplexHandle(points: number[], dimension: number, neighborhoodSize: number, axesMode: EllipsoidAxesMode, maxSimplexDimension: number = 2, maxFiltration?: number): ComplexHandle
```

Build the `computeEllipsoidRipsComplex` complex and keep it inside wasm. Call `dispose()` (or `using`) when done.

Parameters:

- `points: number[]`
- `dimension: number`
- `neighborhoodSize: number`
- `axesMode: EllipsoidAxesMode`
- `maxSimplexDimension: number` (optional, default `2`)
- `maxFiltration: number` (optional)

Returns `ComplexHandle`

Honesty: `WASM_HONESTY.md` § Implementation facts: **Ellipsoid complex**, **Flat typed-array ABI**

##### `computeEllipsoidCechPipeline(points, dimension, neighborhoodSize, axesMode, maxSimplexDimension?, maxFiltration?, coeffField?, options?)`

```typescript
computeEllipsoidCechPipeline(points: number[], dimension: number, neighborhoodSize: number, axesMode: EllipsoidAxesMode, maxSimplexDimension: number = 2, maxFiltration?: number, coeffField: number = 2, options: PipelineOptions = {}): PipelineResult
```

`computeEllipsoidCechComplex` + `computePersistence` in one wasm call. The complex is copied out only with `{ withSimplices: true }`.

Parameters:

- `points: number[]`
- `dimension: number`
- `neighborhoodSize: number`
- `axesMode: EllipsoidAxesMode`
- `maxSimplexDimension: number` (optional, default `2`)
- `maxFiltration: number` (optional)
- `coeffField: number` (optional, default `2`)
- `options: PipelineOptions` (optional, default `{}`)

Returns `PipelineResult`

Honesty: `WASM_HONESTY.md` § Implementation facts: **Ellipsoidal Čech complex**, **Flat typed-array ABI**

##### `buildEllipsoidCechComplexHandle(points, dimension, neighborhoodSize, axesMode, maxSimplexDimension?, maxFiltration?)`

```typescript
buildEllipsoidCechComplexHandle(points: number[], dimension: number, neighborhoodSize: number, axesMode: EllipsoidAxesMode, maxSimplexDimension: number = 2, maxFiltration?: number): ComplexHandle
```

Build the `computeEllipsoidCechComplex` complex and keep it inside wasm. Call `dispose()` (or `using`) when done.

Parameters:

- `points: number[]`
- `dimension: number`
- `neighborhoodSize: number`
- `axesMode: EllipsoidAxesMode`
- `maxSimplexDimension: number` (optional, default `2`)
- `maxFiltration: number` (optional)

Returns `ComplexHandle`

Honesty: `WASM_HONESTY.md` § Implementation facts: **Ellipsoidal Čech complex**, **Flat typed-array ABI**

##### `computeWingPipeline(points2d, q, theta, normalsOrK, maxSimplexDimension?, maxEps?, coeffField?, options?)`

```typescript
computeWingPipeline(points2d: number[], q: number, theta: number, normalsOrK: number[] | number, maxSimplexDimension: number = 3, maxEps: number = Number.POSITIVE_INFINITY, coeffField: number = 2, options: PipelineOptions = {}): PipelineResult
```

`computeWingComplex` + `computePersistence` in one wasm call. The complex is copied out only with `{ withSimplices: true }`.

Parameters:

- `points2d: number[]`
- `q: number`
- `theta: number`
- `normalsOrK: number[] | number`
- `maxSimplexDimension: number` (optional, default `3`)
- `maxEps: number` (optional, default `Number.POSITIVE_INFINITY`)
- `coeffField: number` (optional, default `2`)
- `options: PipelineOptions` (optional, default `{}`)

Returns `PipelineResult`

Honesty: `WASM_HONESTY.md` § Implementation facts: **Wing**, **Flat typed-array ABI**

##### `buildWingComplexHandle(points2d, q, theta, normalsOrK, maxSimplexDimension?, maxEps?)`

```typescript
buildWingComplexHandle(points2d: number[], q: number, theta: number, normalsOrK: number[] | number, maxSimplexDimension: number = 3, maxEps: number = Number.POSITIVE_INFINITY): ComplexHandle
```

Build the `computeWingComplex` complex and keep it inside wasm. Call `dispose()` (or `using`) when done.

Parameters:

- `points2d: number[]`
- `q: number`
- `theta: number`
- `normalsOrK: number[] | number`
- `maxSimplexDimension: number` (optional, default `3`)
- `maxEps: number` (optional, default `Number.POSITIVE_INFINITY`)

Returns `ComplexHandle`

Honesty: `WASM_HONESTY.md` § Implementation facts: **Wing**, **Flat typed-array ABI**

##### `computeBoxFiltrationPipeline(points, dimension, stepSize, alpha, maxSteps?, maxSimplexDimension?, includeBoxes?, coeffField?, options?)`

```typescript
computeBoxFiltrationPipeline(points: number[], dimension: number, stepSize: number, alpha: number, maxSteps?: number, maxSimplexDimension: number = 3, includeBoxes: boolean = false, coeffField: number = 2, options: PipelineOptions = {}): PipelineResult<BoxExtras>
```

`computeBoxFiltration` + `computePersistence` in one wasm call. `extras` carries the step, diagnostics and (opt-in) boxes either way.

Parameters:

- `points: number[]`
- `dimension: number`
- `stepSize: number`
- `alpha: number`
- `maxSteps: number` (optional)
- `maxSimplexDimension: number` (optional, default `3`)
- `includeBoxes: boolean` (optional, default `false`)
- `coeffField: number` (optional, default `2`)
- `options: PipelineOptions` (optional, default `{}`)

Returns `PipelineResult<BoxExtras>`

Honesty: `WASM_HONESTY.md` § Implementation facts: **Box filtration**, **Box filtration: quantization**, **Flat typed-array ABI**

##### `buildBoxFiltrationHandle(points, dimension, stepSize, alpha, maxSteps?, maxSimplexDimension?, includeBoxes?)`

```typescript
buildBoxFiltrationHandle(points: number[], dimension: number, stepSize: number, alpha: number, maxSteps?: number, maxSimplexDimension: number = 3, includeBoxes: boolean = false): ComplexHandle<BoxExtras>
```

Build the `computeBoxFiltration` complex and keep it inside wasm. Call `dispose()` (or `using`) when done.

Parameters:

- `points: number[]`
- `dimension: number`
- `stepSize: number`
- `alpha: number`
- `maxSteps: number` (optional)
- `maxSimplexDimension: number` (optional, default `3`)
- `includeBoxes: boolean` (optional, default `false`)

Returns `ComplexHandle<BoxExtras>`

Honesty: `WASM_HONESTY.md` § Implementation facts: **Box filtration**, **Box filtration: quantization**, **Flat typed-array ABI**

##### `computeKFoldCoverPipeline(points, k, maxSquaredRadius?, maxSimplexDimension?, coeffField?, options?)`

```typescript
computeKFoldCoverPipeline(points: number[] | Float64Array, k: number, maxSquaredRadius?: number, maxSimplexDimension: number = 3, coeffField: number = 2, options: PipelineOptions = {}): PipelineResult<KFoldExtras>
```

`computeKFoldCoverComplex` + `computePersistence` in one wasm call. `extras` carries `mosaicVertices` and `diagnostics` either way.

Parameters:

- `points: number[] | Float64Array`
- `k: number`
- `maxSquaredRadius: number` (optional)
- `maxSimplexDimension: number` (optional, default `3`)
- `coeffField: number` (optional, default `2`)
- `options: PipelineOptions` (optional, default `{}`)

Returns `PipelineResult<KFoldExtras>`

Honesty: `WASM_HONESTY.md` § Implementation facts: **k-fold cover**, **Flat typed-array ABI**

##### `buildKFoldCoverComplexHandle(points, k, maxSquaredRadius?, maxSimplexDimension?)`

```typescript
buildKFoldCoverComplexHandle(points: number[] | Float64Array, k: number, maxSquaredRadius?: number, maxSimplexDimension: number = 3): ComplexHandle<KFoldExtras>
```

Build the `computeKFoldCoverComplex` complex and keep it inside wasm. Call `dispose()` (or `using`) when done.

Parameters:

- `points: number[] | Float64Array`
- `k: number`
- `maxSquaredRadius: number` (optional)
- `maxSimplexDimension: number` (optional, default `3`)

Returns `ComplexHandle<KFoldExtras>`

Honesty: `WASM_HONESTY.md` § Implementation facts: **k-fold cover**, **Flat typed-array ABI**

##### `complexHandleCount()`

```typescript
complexHandleCount(): number
```

Number of complex handles currently holding a simplex tree in this module's wasm heap. For leak checks: it should return to 0 once every handle is disposed.

Returns `number`

Honesty: `WASM_HONESTY.md` § Implementation facts: **Flat typed-array ABI**

#### Lifecycle and utilities

Module loading and teardown. Every other method throws until `initialize()` resolves.

##### `initialize(options?)`

```typescript
async initialize(options: ModuleOptions = {}): Promise<void>
```

Load and initialize the WebAssembly module

Parameters:

- `options: ModuleOptions` (optional, default `{}`)

Returns `Promise<void>`

##### `isInitialized()`

```typescript
isInitialized(): boolean
```

Check if the module is initialized

Returns `boolean`

##### `dispose()`

```typescript
dispose(): void
```

Clean up resources

Returns `void`

<!-- END GENERATED API REFERENCE -->

## Demos

### 1. Python Demo (Native GUDHI)

**File:** `demos/python_alpha_demo.py`

```bash
pip install -r demos/requirements.txt
python3 demos/python_alpha_demo.py
```

### 2. Filtration Animation ⭐

**File:** `demos/filtration_animation_demo.html`

Interactive animation showing how alpha complexes are built progressively.

```bash
python3 -m http.server 8000
# Open: http://localhost:8000/demos/filtration_animation_demo.html
```

### 3. WebAssembly Demo

**File:** `demos/wasm_demo.html`

Real-time weighted alpha complex computation in the browser.

```bash
python3 -m http.server 8000
# Open: http://localhost:8000/demos/wasm_demo.html
```

## Testing

```bash
# Run all tests
npm test

# Run specific test suites
npm run test:types        # Type validation tests
npm run test:wrapper      # TypeScript wrapper tests
node --test test/cech.test.mjs           # Čech complex tests
node --test test/delaunay_cech.test.mjs  # Čech persistence on the Delaunay–Čech complex
npm run test:ellipsoid                   # Rips-type ellipsoid complex tests
npm run test:ellipsoid-cech              # ellipsoidal Čech complex (true nerve) tests
node --test test/wing.test.mjs           # 2D wing complex (flag / Rips-type)
node --test test/box.test.mjs            # box filtration (nerve, step-quantized)
node --test test/kfold.test.mjs          # k-fold cover complex tests
node --test test/witness.test.mjs        # Euclidean witness complex tests
node --test test/distance.test.mjs       # Distance metric tests
node --test test/representations.test.mjs # Persistence representations tests

# Instrumented coverage (source emsdk_env.sh first)
npm run coverage
npm run coverage:ts           # c8 + source maps; reports src/*.ts
npm run coverage:cpp          # LLVM coverage for src/persistent_cohomology.cpp in WASM
```

## Technical Details

### WASM Module Size

- **Measured release size (2026-10-05, without GUDHI):** 1,577,501 bytes (gzip -9: 563,065; brotli -q 11: 420,366) with Emscripten 4.0.15 and Rust 1.98.1 (assertions and stack instrumentation are debug-only). With the landscape kernel and the size-specialized ball and power-sphere code of feat/sweep-and-landscape: 1,596,231 bytes (gzip -9: 569,077; brotli -q 11: 423,994). The build it replaced, with GUDHI's simplex tree, persistent cohomology, bitmap cubical complex and zigzag compiled in (integrate/engine-2026-10 at f99fed34, same toolchain), was 1,699,409 bytes (gzip -9: 609,918; brotli -q 11: 447,471). The Rust core was a separate 215,312-byte module (`dist/rs`) until earlier on 2026-10-05; the build before that change was 1,366,224 bytes plus that module. On 2026-10-01 (1,288,039 bytes), 71,036 bytes were the C++ exception-message helpers, without which every C++ error reaches JS with no message.
- **With the planar coupled alpha builder (2026-10-10):** 1,616,124 bytes (gzip -9: 578,691; brotli -q 11: 430,687), same toolchain. Main without it, built and measured the same day on the same machine, was 1,596,231 bytes (gzip -9: 569,080; brotli -q 11: 424,179), so the builder adds 19,893 bytes (gzip +9,611, brotli +6,508). Its `long double` arithmetic is binary128 in software in WebAssembly.
- **Without Geogram's node.js mount block (2026-10-10, issue #21):** 1,616,065 bytes (gzip -9: 578,685; brotli -q 11: 430,201), 59 bytes less, same toolchain; the glue `persistent_cohomology.mjs` is 109,181 bytes, 758 less.
- Contains this package's C++ (`src/`, `src/geom`), the vendored Geogram Delaunay PSM and the Rust core (`rust/`): the builders in the Features table, the persistence reducer, zigzag, the Rust core (complexes, Rips and 2D/3D cubical persistence, exact diagram distances), and the manual C++ implementations (the greedy Wasserstein fallback, representations). No GUDHI, Boost, Eigen or CGAL header is compiled; `THIRD_PARTY_LICENSES.md` lists the code derived from GUDHI and CGAL
- Optimized with `-O3` and size optimization flags
- Memory growth enabled for large datasets

### Performance

**Every size (2026-10-05).** S and L are two points; the size sweep
([`benchmarks/python_comparison/SWEEP.md`](benchmarks/python_comparison/SWEEP.md))
runs every function that has a Python counterpart at 6 to 9 sizes, from tiny
inputs (10 points, 10 pairs, 8x8 images, 27 zigzag operations), where the fixed
cost of a call decides, to the L inputs or beyond, with the same inputs and
protocol (calls under 25 ms timed in batches on both sides). On the build
without GUDHI it found 26 of 676 like-for-like comparisons slower, all on small
inputs: below crossovers (interpolated) of 15 to 61 points for the weighted
alpha builders and 41 to 84 for the Delaunay–Čech builders, with the Čech
handle and Pipeline. After rewriting `computePersistenceLandscape` and removing
the builders' fixed costs (same outputs, bit for bit): ours is faster in all
676, the smallest ratios being the Čech and Delaunay–Čech handles at 10 points
(x1.14, x1.16 against GUDHI's `DelaunayCechComplex(...).create_simplex_tree`),
the Rips handle at 2,000 points (x1.26) and the alpha handle, Betti numbers and
3D cubical persistence on the smallest inputs (x1.29). In the S/L runs
([`RESULTS.md`](benchmarks/python_comparison/RESULTS.md), run
`sweep-and-landscape`): 172 of 172 like-for-like comparisons faster, the
landscape x2.11 at S and x41.9 at L, the smallest ratio the Rips handle at 200
points (x1.18).

**Without GUDHI (2026-10-05).** The build without GUDHI against its Python
counterparts (run `no-gudhi` of
[`benchmarks/python_comparison`](benchmarks/python_comparison/README.md),
`results/no-gudhi.json`, whose ratios RESULTS.md now shows beside run
`sweep-and-landscape`; every public function that has one, same inputs and
protocol as the run before): of 172 like-for-like comparisons, ours is faster
in 171 and slower in 1 (`computePersistenceLandscape` at 200 pairs, x0.86; that
code did not change then, and the build before, timed in the same session, is
as slow there; it was rewritten since, paragraph above). The run before
(`integrated`) had 170 faster, 2 slower and 4 within 10%; its two losses,
`buildCechComplexHandle` and `buildDelaunayCechComplexHandle` at 200 points
against GUDHI's `DelaunayCechComplex(...).create_simplex_tree` (x0.78, x0.81),
are x1.28 and x1.27 in that run. The functions that harness cannot time, before
against after in one process
([`benchmarks/no_gudhi/RESULTS.md`](benchmarks/no_gudhi/RESULTS.md): the
ellipsoid, wing and box builders, cubical grids of 1, 4 and 5 axes, the 4D Čech
complex, the raw pair exports): 37 cases, none slower by more than 10%, outputs
equal; zigzag persistence 3.5x to 16.6x faster than GUDHI's engine on 19
filtrations ([`docs/ZIGZAG_BACKEND.md`](docs/ZIGZAG_BACKEND.md) §6).

Measured 2026-08-28 against native packages — GUDHI 3.12.0 (Python/C++) and
ripser.py 0.6.15 — with all three run back to back in one session on the same
machine (Apple M2 Ultra, macOS 26.5.2, Node v24.4.0) on bit-identical datasets,
2 warmups + median of 5 runs. Full tables, methodology, and caveats:
[`benchmarks/RESULTS_COMPARISON.md`](benchmarks/RESULTS_COMPARISON.md).

Where tda-wasm stood (ratio = tda-wasm time / native time; **values > 1 mean tda-wasm is slower**). Rips construction is experimental and is listed only as a known gap — not a speed claim. The persistence, cubical, Betti-curve and Rips rows predate the 2026-10-05 flat API, which made those methods faster than GUDHI's Python on the same inputs; see the table after the next paragraphs.

| Operation | vs native GUDHI |
|---|---:|
| Persistence image (20×20, 500 pairs) | **0.45x (faster)** |
| Persistence landscape (500 pairs; the code before the 2026-10-05 rewrite) | ~1.2x (slower) |
| Alpha complex construction (3D, 500 pts; before the 2026-10-05 alpha rewrite, not re-measured) | ~1.6x (slower) |
| Persistence computation (PH on a Rips 2-skeleton; PH was GUDHI's then) | ~3.3x (slower) |
| Cubical complex + persistence (100×100; GUDHI's then) | ~4.1x (slower) |
| Betti curve (200 pts; GUDHI's persistence then) | ~4.6x (slower) |
| Bottleneck distance (500 pairs; the former C++ solver) | ~6.8x (slower) |
| Rips complex construction (200 pts) — known gap, issue 6 | ~104x (slower) |

(Ratios at the largest benchmarked size; release build with SIMD, no
assertions, native WASM exceptions.)

The persistence, cubical, Betti-curve and bottleneck rows were measured
before the 2026-10-05 engine routing and were not re-measured against native
since. In wasm, the routed build runs these methods faster than the build
just before the routing, by 1.1x (Betti curve, persistence of a simplex list)
to 29x (cubical 1024x1024) and 67x (bottleneck, 2,000 points a side):
before/after timings of every routed method on the same inputs are in
[`benchmarks/engine_routing/RESULTS.md`](benchmarks/engine_routing/RESULTS.md).

The alpha row predates the 2026-10-05 rewrite of the weighted alpha builder
and its persistence (CHANGELOG, "Weighted alpha: bulk builder and a direct
reducer"). That entry has the measurements taken since, against GUDHI 3.12
Python on 10,000 and 100,000 points; it does not re-run this table.

The Rips construction ratio in that table was the JS/wasm boundary, not the
engine. At 200 points (complete 2-skeleton, 1,333,500 simplices) GUDHI's
simplex tree took 11 ms to build inside wasm; timed phase by phase, the object
form of `computeRipsComplex` took 1,659 ms, 1,374 ms of it converting the
simplices into JS objects (2026-10-04). Since the flat API (2026-10-05)
`computeRipsComplex` returns typed arrays, and the Rust core builds the Rips
complex, the cubical cells and the order and facets of an explicit complex
without a simplex tree. Against GUDHI 3.12 Python on the same inputs, median
of one run with Python and wasm rounds alternating, both answers compared
([`benchmarks/flat_api/RESULTS.md`](benchmarks/flat_api/RESULTS.md); the
2,000-point noisy torus in R^3, edge <= 0.3, simplices up to dimension 3,
2,185,446 simplices):

| Operation | tda-wasm | GUDHI Python | Ratio |
|---|---:|---:|---:|
| `computeRipsComplex` | 88.4 ms | 961 ms (`RipsComplex` + `create_simplex_tree` + `list(get_filtration())`) | 10.9x faster |
| `computeRipsComplexFromDistanceMatrix` (2,000 x 2,000) | 99.0 ms | 993 ms | 10.0x faster |
| `computeRipsPipeline` (complex + H0-H3) | 312 ms | 1,987 ms | 6.4x faster |
| `computePersistence` (that complex as input) | 454 ms | 3,114 ms (`SimplexTree.insert_batch` + `compute_persistence`) | 6.9x faster |
| `computeBettiNumbers` (at the median value) | 391 ms | 1,195 ms | 3.1x faster |
| `computeBettiCurve` (1,000 grid values) | 456 ms | 5,318 ms (`representations.BettiCurve`) | 11.7x faster |
| `computeCubicalComplex2D` (512 x 512 image, all cells) | 22.4 ms | 67.2 ms (`all_cells()`, values in grid order, unsorted) | 3.0x faster |
| `computeCubicalComplex` (64^3 volume, all cells) | 36.8 ms | 108 ms | 2.9x faster |

On the smaller inputs (200 points, 59,660 simplices; 64 x 64 and 16^3 grids)
the same methods are 2.1x (Betti numbers) to 9.3x (Betti curve) faster.
Objects cost extra (`materialize()` of the
2,185,446 simplices: 148 ms). Who needs the diagram and not the complex calls
`computeRipsPersistence`: 10.5 ms for the 2,000-point cloud above, H0-H2.

Wasserstein is deliberately left out of the table above: when it was measured
the WASM path was Hera's auction OT at a 0.01 relative-error tolerance while
GUDHI uses POT's exact OT. Since 2026-10-05 both are exact; see CHANGELOG.md
for the routed timings. Raw numbers of the old comparison are in the report.

The honest summary for the class methods above: tda-wasm is the only way to
run this toolkit client-side in a browser; for batch computation on a machine
you control, native GUDHI or ripser is faster.

The Rust persistence core (`computeRipsPersistence*` and cubical persistence
of 2D and 3D grids; see "Rust Persistence Core" above) is the exception for
Rips and cubical persistence. Measured 2026-10-04 on the same inputs with the
same parameters, in wasm against native Python, single-threaded, timing only
each library's own call, minimum (median) milliseconds (the core was then a
separate wasm-bindgen module returning a `Float64Array`; it is the same code,
now linked into the main module):

| Case | Rust core (wasm) | Fastest native |
|---|---:|---:|
| Rips, 200 points, no threshold, H0-H1 | 0.76 (0.84) | 4.08 (4.55) GUDHI RipsPersistence |
| Rips, 1000 points, threshold 0.15, H0-H1 | 3.08 (3.21) | 12.42 (14.25) GUDHI RipsPersistence |
| Rips, 500-point sphere, threshold 0.5, H0-H2 | 1.45 (1.53) | 5.31 (5.61) GUDHI RipsPersistence |
| Rips, 800-point circle, no threshold, H0-H1 | 151 (157) | 2,830 (2,976) GUDHI RipsPersistence |
| Cubical 1024x1024, T-construction | 65 (67) | 132 (141) CubicalRipser `tcripser` |
| Cubical 1024x1024, V-construction | 66 (67) | 126 (131) CubicalRipser `cripser` |
| Cubical 64^3 noise, T-construction | 243 (264) | 471 (477) CubicalRipser `tcripser` |

Every row's diagram matches. On these inputs no native library is faster;
the smallest margin is against CubicalRipser on the large cubical inputs,
1.9x by minimum (1024x1024 V-construction and 64^3 noise) and 1.8x by median
(64^3 noise). Protocol, all libraries and notes:
[`benchmarks/rust_core/RESULTS.md`](benchmarks/rust_core/RESULTS.md). The
class methods that run the core return the same Float64Array of pairs; on
2026-10-05 (another 1024x1024 image, other load) `computeCubicalPersistence2D`
took 75.5 ms and the V-construction 69.8 ms (minimum,
`benchmarks/engine_routing/`, when those methods also built pair objects).

**Commutative ladders against commutazzio (2026-10-10).** `decomposeCL4`
against commutazzio 0.5.2's CL(4) decomposition, with commutazzio installed
without fzzpy, so FZZ is not installed and never runs
([`benchmarks/ladder_decomposition/RESULTS.md`](benchmarks/ladder_decomposition/RESULTS.md)).
All 471 decompositions agree: 115 ladder filtrations with n ≤ 4 over GF(2),
GF(3) and GF(5), and 42 of them also over GF(7), GF(11) and GF(32749). Median
of 5 alternated rounds on one Apple M2 Ultra with other jobs running: at
GF(2), on 4 inputs of 17 to 17,158 simplices, commutazzio's time is 27.0× to
50.4× ours; at GF(32749), on a 508-simplex input, 3,429×.

- **Computation:** All processing happens client-side, no server required
- **Browser Support:** Chrome 91+, Firefox 89+, Safari 16.4+, Edge 91+,
  Node engines >=22; CI tests Node 22 and 24 (the release build uses WASM SIMD and native WASM exceptions)

### Architecture

```
┌─────────────────────────────────────┐
│   JavaScript/TypeScript Application │
├─────────────────────────────────────┤
│   TypeScript Wrapper (Type-Safe)    │
├─────────────────────────────────────┤
│   Emscripten Bindings (embind)      │
├─────────────────────────────────────┤
│   C++ core                          │
│   ├── Alpha Complex (src/geom)      │
│   ├── Čech Complex (src/geom)       │
│   ├── Delaunay–Čech (src/geom)      │
│   ├── Ellipsoid Rips (src/geom)    │
│   ├── Ellipsoid Čech (src/geom)    │
│   ├── Wing Complex (src/geom, 2D)  │
│   ├── Box Filtration (src/geom)    │
│   ├── k-Fold Cover (src/geom)      │
│   ├── Witness Complex (src/geom)    │
│   ├── Persistence reducer (src/geom)│
│   ├── Zigzag, FastZigzag (src/geom) │
│   ├── Wasserstein fallback (greedy) │
│   └── Representations (manual)      │
├─────────────────────────────────────┤
│   Rust core (rust/tda-core, C ABI)  │
│   ├── Rips complex and persistence  │
│   ├── Rips cycles and cocycles      │
│   ├── Explicit complexes (validate, │
│   │   order, lower)                 │
│   ├── Flag complexes from edges     │
│   ├── Cubical cells (any dimension) │
│   ├── Cubical persistence (2D, 3D)  │
│   └── Bottleneck, Wasserstein (exact)│
├─────────────────────────────────────┤
│   Geogram Delaunay PSM (BSD-3)      │
│   Weighted regular triangulation    │
└─────────────────────────────────────┘
```

### Geometry kernel

`src/geom/` holds the permissive geometry that used to come from CGAL:
minimal enclosing balls (Welzl), power spheres, weighted alpha filtration
values, the Čech and Delaunay–Čech complexes, farthest-point
subsampling, the weak witness complex, the Rips-type ellipsoid complex, the
ellipsoidal Čech complex (the nerve over the same ellipsoids), a 2D wing complex
(flag / Rips-type, never a nerve) and the box filtration (a nerve, by Helly for
boxes). The weighted regular triangulation comes from the vendored Geogram
Delaunay PSM, which carries its own exact predicates; the box filtration touches
none of it, being pure interval arithmetic.

Arithmetic is double precision, so the same numerical caveats as the former
`CGAL::Epick_d` build apply to near-degenerate input; exactly degenerate input
(coplanar, collinear, coincident) is routed to explicit lower-rank code paths.
Every path is pinned to fixtures generated from the old CGAL-backed binary —
see `test/native/` — except the two ellipsoid complexes, which have no
CGAL-backed predecessor to record. Their birth radii come out of iterative
solvers, so bit-exact pinning across compilers is neither achievable nor
meaningful; they are gated instead on independent verifiers plus reductions to
code that is oracled. The Rips-type one uses a K-function sign-change verifier
plus agreement with two external implementations (reasoning in
`test/native/gen_ellipsoid_fixture.py`); the Čech one uses an independent primal
verifier applied to every simplex of a real complex, the source paper's own
printed Section 2.4 number, and the isotropic reduction to the Čech complex.
Alpha, Čech, sampling and witness are pinned to fixtures generated from the
old CGAL-backed binary — see `test/native/`. The wing complex and the
box filtration have no such oracle (neither has a reference implementation);
they are pinned to independent native tests in `test/native/test_wing.cpp` and
`test/native/test_box.cpp`. The box filtration's oracles are an arrangement-
vertex enumeration of its growth objective and an all-subset nerve simulator
that never uses the Helly shortcut.

**Precision.** The triangulation *combinatorics* are decided by Geogram's
exact predicates. Filtration *values* are computed in double precision, and
degeneracy is detected by relative tolerance rather than by an exact kernel, so
values carry rounding at the last few bits. This is the same class of caveat
the old `CGAL::Epick_d` build had, not a regression from it.

**Emission order.** The order in which simplices are returned among equal
filtration values is not part of the API and is not guaranteed stable across
versions or builds. Treat the result as a set of (vertices, filtration)
records; do not index into the returned array by position and expect the same
simplex next release.

**Reproducibility.** For point clouds in general position the output is fully
reproducible — same simplices, same order, same values on every call (measured:
40/40 random double-precision clouds of 20–220 points identical across repeated
calls). For **exactly degenerate** input, where several points are cospherical
— integer lattices are the common case — more than one regular triangulation is
valid, and which one Geogram returns is *not* reproducible: its point-insertion
order is randomized from `std::random_device` and from a process-global RNG
that advances between calls. On such input the simplex set itself can differ
between two calls in the same process (measured: 40/40 integer-grid clouds
differed). The alpha complexes built from different valid triangulations of the
same cospherical points are homotopy equivalent, so this is not expected to move
the persistence diagram — but the simplex list is genuinely not stable. If you
need bit-reproducible simplex lists on lattice data, perturb the input into
general position first.

### Memory Management

- Automatic cleanup via RAII in C++
- Manual `.delete()` calls for Emscripten vectors in TypeScript
- Typed-array results own no wasm memory: they are copies made when the call
  returns. Complex handles (`build*Handle`) do, until `dispose()`
- Smart bounds checking and validation
- See `src/persistent_cohomology.ts` for memory management patterns

## Project Structure

```
tda-wasm/
├── src/
│   ├── persistent_cohomology.cpp       # Main C++ WASM implementation
│   ├── geom/                           # Permissive geometry (CGAL-free)
│   ├── persistent_cohomology.ts        # TypeScript wrapper
│   ├── persistent_cohomology_types.ts  # Type definitions
│   ├── types.ts                        # Core types (legacy)
│   └── index.ts                        # Public package entry point
├── dist/                               # Build outputs (gitignored)
│   ├── persistent_cohomology.mjs       # ES6 module
│   ├── persistent_cohomology.wasm      # WebAssembly binary
│   └── *.js                            # TypeScript compiled output
├── test/                               # Test suites
│   ├── cech.test.mjs                   # Čech complex tests
│   ├── delaunay_cech.test.mjs          # Delaunay–Čech vs full Čech and GUDHI
│   ├── wing.test.mjs                   # 2D wing complex tests
│   ├── kfold.test.mjs                  # k-fold cover complex tests
│   ├── distance.test.mjs               # Distance metric tests
│   ├── representations.test.mjs        # Persistence representations tests
│   ├── native/                         # Native C++ tests for src/geom
│   └── *.test.mjs                      # Other test suites
├── demos/                              # Comprehensive demos
├── examples/                           # Basic usage examples
├── scripts/                            # Build scripts
│   └── build_ph.sh                     # Main persistent cohomology build
├── third_party/                        # Vendored deps (Geogram)
├── rust/                               # Rust persistence core (linked into the wasm)
├── ladder/                             # Commutative-ladder engine (tda-wasm/ladder)
└── alpha-complex-demo/                 # React demo app
```

## Common Use Cases

### 1. Shape Analysis

```typescript
// Detect topological features in point clouds (Rips is experimental)
const complex = gudhi.computeRipsComplex(pointCloud, 3, 1.0);
const pairs = gudhi.computePersistence(complex); // Float64Array [dimension, birth, death] * m

// Count loops and voids
const count = (d) => { let n = 0; for (let i = 0; i < pairs.length; i += 3) if (pairs[i] === d) n++; return n; };
const loops = count(1);
const voids = count(2);
```

### 2. Image Processing

```typescript
// Analyze grayscale image topology
const pairs = gudhi.computeCubicalPersistence2D(imageData, width, height);

// Count classes alive at each filtration value (intervals are [birth, death))
const filtration = Array.from({length: 256}, (_, i) => i);
const betti = filtration.map(value => {
  const byDimension = [];
  for (const pair of materialize(pairs)) {
    if (pair.birth <= value && value < pair.death) {
      byDimension[pair.dimension] = (byDimension[pair.dimension] || 0) + 1;
    }
  }
  return byDimension;
});
```

### 3. Machine Learning Feature Extraction

```typescript
// Convert persistence diagram to fixed-size vector
const image = gudhi.computePersistenceImage(
  pairs,     // the Float64Array (or materialize(pairs))
  [50, 50],  // 50x50 = 2500 features
  'auto',
  0.05
);

// Use image.image as ML features
const features = image.image;  // length: 2500
```

### 4. Comparing Point Clouds

```typescript
// Compare two shapes via persistence diagrams
const diagram1 = gudhi.computePersistence(complex1);
const diagram2 = gudhi.computePersistence(complex2);

// Bottleneck distance (stable metric)
const similarity = gudhi.computeBottleneckDistance(diagram1, diagram2);
```

## Contributing

See [CONTRIBUTING.md](CONTRIBUTING.md) for the build and test commands and the
oracle and fixture rules. Report security issues as described in
[SECURITY.md](SECURITY.md), not in public issues.

## References and citation

- [GUDHI Library](https://gudhi.inria.fr/) - The reference C++/Python TDA library; a test oracle here
- [Emscripten](https://emscripten.org/) - C++ to WebAssembly compiler
- [Geogram](https://github.com/BrunoLevy/geogram) - Delaunay triangulation (PSM)
- [Persistent Homology](https://en.wikipedia.org/wiki/Persistent_homology) - Theory background

For full provenance — the papers behind each algorithm in `src/geom` and the Rust core, the licenses and canonical citations of Geogram and of Hera and Ripser (vendored until 2026-10-05), and the oracles used only in tests (GUDHI among them) — see [docs/REFERENCES.md](docs/REFERENCES.md). To cite this software itself, use [CITATION.cff](CITATION.cff) (also readable via GitHub's "Cite this repository" button). Citations for the original research this package implements belong to the papers listed there, not to this package.

## License

**MIT** — see the LICENSE file.

Earlier releases (v0.1.x) were GPL-3.0-or-later because the binary statically
linked CGAL's GPL dD Triangulations package. CGAL has been replaced: the
weighted triangulation now comes from the BSD-licensed Geogram Delaunay PSM,
and the remaining geometry (min enclosing balls, alpha filtration values,
Čech complex, 2D wing complex, farthest-point subsampling and the weak
witness complex) is MIT code in `src/geom/`, and the bottleneck distance is
in the Rust core (`rust/tda-core/src/diagram/mod.rs`). No CGAL
header is included or compiled. Since 2026-10-05 no GUDHI header is either:
the simplex tree, persistent cohomology, bitmap cubical complex and zigzag
persistence GUDHI provided are replaced by this package's C++ and Rust core.
Of the pieces once transcribed from GUDHI, the weak witness enumeration and
the dimension-0 union-find are rewritten from their definitions and the
cubical lower-star propagation is gone; farthest-point sampling
(`src/geom/sampling.hpp`) is still an edited port of GUDHI 3.11.0's
`choose_n_farthest_points` (MIT, Copyright (C) 2016 Inria; the notice is in
the file), and the enclosing-ball value rule of the Čech builders is GUDHI's
`MEB_filtration.h` rule implemented on this package's own code. The network
simplex pivot of the Rust core's Wasserstein distance is derived from LEMON
1.3.1 (Boost Software License 1.0). Full attribution for all bundled
libraries is in [THIRD_PARTY_LICENSES.md](THIRD_PARTY_LICENSES.md).
