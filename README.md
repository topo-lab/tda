# tda-wasm

An unofficial WebAssembly port of **selected** GUDHI TDA algorithms (plus a few manual C++ paths) for the browser and Node.js. This is **not** a complete GUDHI port and does not include all GUDHI TDA algorithms — see the Features table for what is actually compiled.

> **Note:** This is an independent, unofficial WebAssembly build. GUDHI is a project of [Inria](https://gudhi.inria.fr/); this package is not affiliated with or endorsed by the GUDHI team. Licensed **MIT** (see [License](#license)).

## Features

| Feature | Status | Backend | Notes |
|---------|--------|---------|-------|
| **Alpha Complex** | Stable | `src/geom` + Geogram | Weighted/unweighted via Geogram regular (weighted Delaunay) triangulations; GUDHI's filtration algorithm reimplemented without CGAL |
| **Persistent Cohomology** | Stable | GUDHI native | Configurable coefficient fields, persistence pairs |
| **Cubical Complex** | Stable | GUDHI native | 1D, 2D, and 3D image data |
| **Vertex Cubical Persistence** | Experimental | `src/geom` | Original C++17 2D V-filtration H₀/H₁ via primal and planar-dual union-find over F₂; compiled to WASM. No 3D or lookup-table optimization yet |
| **Zigzag Persistence** | Stable | GUDHI native + `src/geom` | Insertions and removals supported. Two backends: the default GUDHI `Zigzag_persistence`, and an opt-in FastZigzag conversion path (`*Fast`) that converts the zigzag to one ordinary filtration and reduces it over Z/2 — same input contract, same output, pinned bar-for-bar against the default on every fixture. See `docs/ZIGZAG_BACKEND.md`. JSON GUDHI ground-truth fixture is **insert-only** (standard persistence via the zigzag API; no deletions). |
| **Čech Complex** | Stable | `src/geom` | Welzl minimal-enclosing-ball computations |
| **Ellipsoid Complex (Rips-type)** | Experimental | `src/geom` | **Flag complex** (Rips-type), not a nerve — which is what the source paper builds and says it builds. Anisotropic ellipsoids from local PCA, per [arXiv:2408.11450](https://arxiv.org/abs/2408.11450). 2D/3D only. The nerve over the same ellipsoids is the separate builder below |
| **Ellipsoidal Čech Complex** | Experimental | `src/geom` | **True nerve (ellipsoidal Čech).** Ellipsoids are convex, so every subfamily intersection is convex, the cover is good at every radius and the nerve lemma applies — this complex is homotopy equivalent to the union of the growing ellipsoids at every scale. Per-simplex minimal intersection radius, per [arXiv:2606.01548](https://arxiv.org/abs/2606.01548). Same ellipsoids as the row above; 2D/3D only |
| **Wing Complex** | Experimental | `src/geom` | 2D **flag complex (Rips-type)**, never a nerve. First public implementation of Weng–Zhao 2026 (doi:10.3934/math.2026034). Analytic pair births. `computeWingGeometry` returns the wings themselves — including the normals the builder estimated — so a renderer never re-estimates them. 3D is open research and is not implemented. |
| **Box Filtration** | Experimental | `src/geom` | 2D/3D **nerve (= flag, by Helly for boxes)** of a cover by grown axis-aligned boxes; step-quantized filtration. First public implementation of [arXiv:2404.05859](https://arxiv.org/abs/2404.05859) (the authors' repo is deleted). Bar endpoints are multiples of the step size π — a resolution you choose, not noise. No LP solver: the paper's growth program is solved in closed form |
| **k-Fold Cover Complex** | Stable | `src/geom` + Geogram | **Exact (order-k Delaunay nerve).** Order-k Delaunay mosaic filtered by the squared radius function; its persistence equals the multicover persistence of `{x : |B(x,r) ∩ X| ≥ k}` exactly (Edelsbrunner–Osang "Almost Nerve" lemma), so no approximation tag applies. 3D, unweighted points only; coincident and exactly cospherical input (unjittered lattices from k = 2 on) is rejected, not degraded |
| **Euclidean Witness Complex** | Experimental | `src/geom` | *Weak* witness complex only, matching GUDHI `Euclidean_witness_complex` semantics; the strong variant is not wired up. Landmarks via deterministic farthest-point sampling (fixed starting index), not random |
| **Bottleneck Distance** | Stable | `src/geom` | Exact bottleneck distance between persistence diagrams; the `epsilon` parameter is accepted but ignored |
| **Rips Complex** | Experimental | GUDHI native | Uses GUDHI `Rips_complex`; explicitly named manual simplex-tree fallback is retained and differential-tested |
| **Wasserstein Distance** | Experimental | Hera | Auction-based q-Wasserstein optimal transport (Hera default relative-error tolerance 0.01); explicit `*Greedy` fallback remains approximate |
| **Betti Curves** | Experimental | Manual C++ | Counts features alive at each filtration value |
| **Persistence Landscapes** | Experimental | Manual C++ | Triangle-formula landscape function evaluation |
| **Persistence Images** | Experimental | Manual C++ | Gaussian kernel rendering onto 2D grid |

## Installation

This package is **not published to the public package registry** (pending founder go-public). There is no working registry install today. Use a GitHub release tarball or build from source.

Note on the packaged tarball: `package.json` ships `src/` alongside the built
`dist/`, but that source is there for reference only — it cannot be compiled
from the tarball. Building the WebAssembly module also needs the repository's
`third_party/` directory (the vendored Geogram Delaunay PSM and Hera), which is
not included in the package. Build from a repository clone, not from the
tarball.

### Option 1: GitHub Releases (Direct Download)

Download pre-built releases from [GitHub Releases](https://github.com/topo-lab/tda-wasm/releases) (private until public launch):

```bash
# v0.1.0 is the current tagged version
wget https://github.com/topo-lab/tda-wasm/releases/download/v0.1.0/tda-wasm-dist.tar.gz
tar -xzf tda-wasm-dist.tar.gz
```

Then use directly in your project:

```typescript
import { GudhiPersistentCohomology } from './dist/persistent_cohomology.js';
```

### Option 2: Build from Source (For Development)

**Prerequisites:**
- Emscripten SDK 3.1.6+ (`source emsdk_env.sh`)
- GUDHI headers (set `GUDHI_INCLUDE_DIR` if not in default paths)
- Boost and Eigen headers (auto-detected; override with `BOOST_INCLUDE_DIR` / `EIGEN_INCLUDE_DIR`)
- Node.js 18+ (CI tests Node 20 only)

CGAL is **not** required. Geogram is vendored in `third_party/geogram_delaunay`
and compiled as part of the build.

**Build:**

```bash
git clone https://github.com/topo-lab/tda-wasm.git
cd tda-wasm
npm install
npm run build
```

This compiles the C++ code to WebAssembly (last measured 1,040 KiB on 2026-09-05; remeasure after rebuild) and builds TypeScript bindings.

## Quick Start

### Basic Example (weighted alpha — `src/geom` + Geogram, stable)

Start here. Rips is GUDHI-native now but remains an experimental API, so this stable weighted-alpha path is still the recommended first example.

Import from the extracted v0.1.0 dist tarball (the public package is not published yet).

```typescript
import { GudhiPersistentCohomology } from './dist/persistent_cohomology.js';

const gudhi = new GudhiPersistentCohomology();
await gudhi.initialize();

const points = [
  { x: 1, y: -1, z: -1, weight: 4 },
  { x: -1, y: 1, z: -1, weight: 4 },
  { x: -1, y: -1, z: 1, weight: 4 },
  { x: 1, y: 1, z: 1, weight: 4 },
  { x: 2, y: 2, z: 2, weight: 1 },
];
const complex = gudhi.computeWeightedAlphaComplex(points);
const persistence = gudhi.computePersistence(complex.simplices);

console.log('Persistence pairs:', persistence.pairs);
console.log('Betti numbers:', gudhi.computeBettiNumbers(complex.simplices, -2.0));

gudhi.dispose();
```

## Development

### Available Scripts

```bash
# Build everything (TypeScript + WebAssembly)
npm run build

# Build only WebAssembly module
npm run build:wasm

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
```

### Build Configuration

The build script supports environment variables:

```bash
# Debug build with symbols
BUILD_MODE=debug npm run build:wasm

# Size-optimized build
BUILD_MODE=size npm run build:wasm

# Custom include directories
GUDHI_INCLUDE_DIR=/path/to/gudhi \
EIGEN_INCLUDE_DIR=/path/to/eigen3 \
npm run build:wasm
```

## Usage Examples

### Rips Complex and Persistence

> **Experimental.** The default path uses GUDHI `Rips_complex`. The former manual simplex-tree expansion remains available as `computeRipsComplexManual` and `computeRipsComplexFromDistanceMatrixManual`; differential tests compare both implementations on identical inputs.

```typescript
import { GudhiPersistentCohomology } from './dist/persistent_cohomology.js';

const gudhi = new GudhiPersistentCohomology();
await gudhi.initialize();

// 2D point cloud
const points = [
  0, 0,
  1, 0,
  0, 1,
  1, 1
];

// Compute Rips complex
const complex = gudhi.computeRipsComplex(
  points,
  2,          // dimension
  1.5,        // max edge length
  2           // max simplex dimension
);

// Compute persistent homology
const persistence = gudhi.computePersistence(complex.simplices, 2);

console.log('Found', persistence.pairs.length, 'persistence pairs');
console.log('H0 pairs:', persistence.pairsByDimension[0] || 0);
console.log('H1 pairs:', persistence.pairsByDimension[1] || 0);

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

console.log('Čech complex has', cechComplex.simplices.length, 'simplices');
```

### Ellipsoid Complex (Rips-type)

The Rips-type ellipsoid complex of [arXiv:2408.11450](https://arxiv.org/abs/2408.11450) (Canova, Kališnik, Moser, Rieck, Žegarac). Each point gets an anisotropic ellipsoid oriented by a local PCA frame, an edge appears when two ellipsoids first touch, and higher simplices come from flag expansion.

This is a **flag complex**, which is what the paper builds and says it builds (Def. 2.2: "the Rips-type ellipsoid complex is a *flag complex*"). It is **not a nerve** and no nerve lemma applies to it. The paper's §2.1 considers the Čech-like nerve variant and rejects it as computationally too expensive; that construction is a separate builder that does not exist in this package.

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

console.log('Ellipsoid complex has', ellipsoidComplex.simplices.length, 'simplices');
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

First public implementation of Weng–Zhao, *Persistent homology via curvature-adaptive wing complexes*, AIMS Mathematics 11(1):785–809, 2026, doi:[10.3934/math.2026034](https://doi.org/10.3934/math.2026034). **2D only.** The complex is the **flag complex (Rips-type)** of pairwise wing intersection — not a nerve.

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

console.log('Wing complex has', wingComplex.simplices.length, 'simplices');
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
console.log('simplices:', kfold.simplices.length);

const persistence = gudhi.computePersistence(kfold.simplices, 3, 2);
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

First public implementation of Alvarado, Gupta and Krishnamoorthy, *Box
Filtration*, [arXiv:2404.05859](https://arxiv.org/abs/2404.05859). The
repository that paper advertises is deleted (404), so this is written from the
definitions.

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
const persistence = gudhi.computePersistence(box.simplices, 2);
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

*Weak* witness complex only (GUDHI `Euclidean_witness_complex`); strong witness complex is not implemented. Landmarks are chosen from the input points via GUDHI's deterministic farthest-point sampling (`choose_n_farthest_points`, fixed starting index) — not `pick_n_random_points`, so the same input always produces the same landmark set. Vertex ids in the result index into the internally chosen landmark subset (in farthest-point selection order), not into the original `points` array.

```typescript
// numLandmarks landmarks are sampled from points via farthest-point sampling
const witnessComplex = gudhi.computeEuclideanWitnessComplex(
  points,
  2,          // dimension
  10,         // numLandmarks
  0.5,        // max alpha^2 (squared relaxation parameter)
  2           // max simplex dimension
);

console.log('Witness complex has', witnessComplex.simplices.length, 'simplices');
```

### Bottleneck and Wasserstein Distance

```typescript
// Compute two persistence diagrams
const diagram1 = gudhi.computePersistence(complex1.simplices);
const diagram2 = gudhi.computePersistence(complex2.simplices);

// Bottleneck distance (L∞ metric)
const bottleneck = gudhi.computeBottleneckDistance(
  diagram1.pairs,
  diagram2.pairs
);

// q-Wasserstein optimal transport via Hera; bottleneck above is exact
const wasserstein = gudhi.computeWassersteinDistance(
  diagram1.pairs,
  diagram2.pairs,
  2  // q parameter
);

console.log('Bottleneck distance:', bottleneck);
console.log('Hera 2-Wasserstein:', wasserstein);

// Explicit legacy fallback: one-sided greedy approximation, not OT
const wassersteinGreedy = gudhi.computeWassersteinDistanceGreedy(
  diagram1.pairs,
  diagram2.pairs,
  2
);
```

### Betti Curves

```typescript
// Compute Betti numbers at specific filtration values
const filtrationValues = [0, 0.5, 1.0, 1.5, 2.0];
const bettiCurve = gudhi.computeBettiCurve(
  complex.simplices,
  filtrationValues
);

// bettiCurve[i] = [β₀, β₁, β₂, ...] at filtration value i
console.log('Betti numbers at t=1.0:', bettiCurve[2]);
```

### Persistence Landscapes

```typescript
// Compute 1st and 2nd landscape functions
const evaluationPoints = Array.from({length: 100}, (_, i) => i * 0.1);

const landscape1 = gudhi.computePersistenceLandscape(
  persistence.pairs,
  1,  // first landscape
  evaluationPoints
);

const landscape2 = gudhi.computePersistenceLandscape(
  persistence.pairs,
  2,  // second landscape
  evaluationPoints
);

console.log('Max λ₁(x):', Math.max(...landscape1));
console.log('Max λ₂(x):', Math.max(...landscape2));
```

### Persistence Images

```typescript
// Convert persistence diagram to 2D image for ML
const image = gudhi.computePersistenceImage(
  persistence.pairs,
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

The existing GUDHI cubical methods below use a **top-dimensional-cell
filtration (T-filtration)**: each input number belongs to a pixel/voxel.

**Axis order.** Input arrays are row-major — x varies fastest, then y, then z.
The explicit `dimensions` argument follows GUDHI's bitmap convention, where
`dimensions[0]` is the **fastest-varying** axis: `[width, height]` for an
image, `[width, height, depth]` for a volume. The `*2D` / `*3D` convenience
methods take `(data, width, height[, depth])` and build that vector for you,
and `CubicalComplexResult.dimensions` reports it in the same order. Passing
the reverse order does not transpose the picture; it reads the flat array with
the wrong stride, which is a no-op only when the grid is square.

```typescript
// 1D example (time series)
const timeSeries = [1.0, 2.5, 1.5, 3.0, 0.5];
const cubical1D = gudhi.computeCubicalComplex([5], timeSeries);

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
enters at the maximum value of its incident vertices. The implementation is an
original C++17 primal/planar-dual union-find implementation over F₂, compiled
to WebAssembly. It returns positive-length H₀ and H₁ intervals and the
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

Zigzag persistence allows insert and remove operations. The recorded JSON ground truth is an insert-only SimplexTree subset, not a full zigzag-with-deletions benchmark.

The JSON ground-truth fixture (`test/ground_truth.json` → `zigzag_persistence`) is **insert-only** — a growing triangle with no deletions (standard persistence through the zigzag API). True insert-then-remove coverage is in the GUDHI C++ documentation example tests, not that JSON fixture.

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

// Second backend, same input and same output: the FastZigzag conversion path.
// It converts the zigzag to a single ordinary filtration (Dey and Hou, ESA 2022,
// arXiv:2204.11080) and reduces that over Z/2. Faster on long filtrations, Z/2
// only, and no representative cycles. Measurements: docs/ZIGZAG_BACKEND.md.
const fast = gudhi.computeZigzagPersistenceFast(operations);
const fastFiltered = gudhi.computeFilteredZigzagPersistenceFast(operations);
```

## API Reference

### Core Types

```typescript
// Persistence pair
interface PersistencePair {
  dimension: number;    // 0=components, 1=loops, 2=voids
  birth: number;        // When feature appears
  death: number;        // When feature disappears (Infinity for essential)
}

// Simplex
interface Simplex {
  vertices: number[];   // Vertex indices
  filtration: number;   // Filtration value
}

// Alpha complex result
interface AlphaComplexResult {
  simplices: Simplex[];
  vertices: number;
  dimension: number;
  dimensionCounts: Record<number, number>;
}

// Persistence result
interface PersistenceResult {
  pairs: PersistencePair[];
  dimension: number;
  pairsByDimension: Record<number, number>;
  essentialCount: number;
}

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

### Main Class: GudhiPersistentCohomology

```typescript
class GudhiPersistentCohomology {
  // Initialization
  async initialize(options?: ModuleOptions): Promise<void>
  isInitialized(): boolean
  dispose(): void

  // Simplicial Complexes
  // Weighted alpha complex (src/geom + Geogram; the stable, recommended path).
  // Filtration values are squared radii. maxSquaredRadius drops simplices born
  // after that value; omitted or Infinity means unbounded (default).
  computeWeightedAlphaComplex(points: Point3D[], maxSquaredRadius?: number): AlphaComplexResult
  computeRipsComplex(points: number[], dimension: number, maxEdgeLength: number, maxSimplexDimension?: number): AlphaComplexResult
  computeRipsComplexFromDistanceMatrix(distanceMatrix: number[], numPoints: number, maxEdgeLength: number, maxSimplexDimension?: number): AlphaComplexResult
  computeRipsComplexManual(points: number[], dimension: number, maxEdgeLength: number, maxSimplexDimension?: number): AlphaComplexResult
  computeRipsComplexFromDistanceMatrixManual(distanceMatrix: number[], numPoints: number, maxEdgeLength: number, maxSimplexDimension?: number): AlphaComplexResult
  computeCechComplex(points: number[], dimension: number, maxRadius: number, maxSimplexDimension?: number): AlphaComplexResult
  // Rips-type ellipsoid complex: a FLAG complex, not a nerve. 2D/3D only.
  // Filtration values are twice the birth radius (Rips-comparable scale), and
  // maxFiltration is in those same units.
  computeEllipsoidRipsComplex(points: number[], dimension: number, neighborhoodSize: number, axesMode: EllipsoidAxesMode, maxSimplexDimension?: number, maxFiltration?: number): AlphaComplexResult
  // Ellipsoidal Čech complex: a TRUE NERVE over the same ellipsoids. 2D/3D only.
  // Same filtration convention as the flag builder above, so the two are
  // directly comparable; computeCechComplex emits the radius, not twice it.
  computeEllipsoidCechComplex(points: number[], dimension: number, neighborhoodSize: number, axesMode: EllipsoidAxesMode, maxSimplexDimension?: number, maxFiltration?: number): AlphaComplexResult
  computeEllipsoidGeometry(points: number[], dimension: number, neighborhoodSize: number, axesMode: EllipsoidAxesMode): EllipsoidGeometry[]
  computeWingComplex(points2d: number[], q: number, theta: number, normalsOrK: number[] | number, maxSimplexDimension?: number, maxEps?: number): AlphaComplexResult  // 2D flag / Rips-type, never nerve
  // The wings the builder built, normals included: pass the same arguments.
  // Feeding the returned normals back in as normalsOrK rebuilds the same
  // complex bit for bit, so a renderer never has to re-estimate.
  computeWingGeometry(points2d: number[], q: number, theta: number, normalsOrK: number[] | number): WingGeometry[]
  computeKFoldCoverComplex(points: number[], k: number, maxSquaredRadius?: number, maxSimplexDimension?: number): KFoldCoverResult  // exact order-k Delaunay nerve, 3D unweighted
  // Box filtration: a NERVE (= flag, by Helly for boxes). 2D/3D. Filtration
  // values are exact multiples of the step size, so diagrams are quantized.
  computeBoxFiltration(points: number[], dimension: number, stepSize: number, alpha: number, maxSteps?: number, maxSimplexDimension?: number, includeBoxes?: boolean): BoxFiltrationResult
  computeEuclideanWitnessComplex(points: number[], dimension: number, numLandmarks: number, maxAlphaSquare: number, maxSimplexDimension?: number): AlphaComplexResult  // weak witness only
  // dimensions[0] is the fastest-varying axis: [width, height] for a
  // row-major image, [width, height, depth] for a row-major volume.
  computeCubicalComplex(dimensions: number[], data: number[]): CubicalComplexResult
  computeCubicalComplex2D(data: number[], width: number, height: number): CubicalComplexResult
  computeCubicalComplex3D(data: number[], width: number, height: number, depth: number): CubicalComplexResult
  computeCubicalPersistence(dimensions: number[], data: number[], coeffField?: number): PersistenceResult
  computeCubicalPersistence2D(data: number[], width: number, height: number, coeffField?: number): PersistenceResult
  computeCubicalPersistenceFromVertices2D(data: number[] | Float64Array, width: number, height: number): PersistenceResult

  // Persistent Homology
  computePersistence(simplices: Simplex[], coeffField?: number): PersistenceResult
  computeBettiNumbers(simplices: Simplex[], filtrationValue: number, coeffField?: number): number[]
  filterByLifetime(pairs: PersistencePair[], minLifetime: number): PersistencePair[]
  getPersistencePairsByDimension(pairs: PersistencePair[], dimension: number): PersistencePair[]
  getEssentialPairs(pairs: PersistencePair[]): PersistencePair[]

  // Distance Metrics
  computeBottleneckDistance(pairs1: PersistencePair[], pairs2: PersistencePair[], epsilon?: number): number
  computeBottleneckDistanceForDimension(pairs1: PersistencePair[], pairs2: PersistencePair[], dimension: number, epsilon?: number): number
  computeWassersteinDistance(pairs1: PersistencePair[], pairs2: PersistencePair[], q?: number): number
  computeWassersteinDistanceForDimension(pairs1: PersistencePair[], pairs2: PersistencePair[], dimension: number, q?: number): number
  computeWassersteinDistanceGreedy(pairs1: PersistencePair[], pairs2: PersistencePair[], q?: number): number
  computeWassersteinDistanceForDimensionGreedy(pairs1: PersistencePair[], pairs2: PersistencePair[], dimension: number, q?: number): number

  // Persistence Representations
  computeBettiCurve(simplices: Simplex[], filtrationValues: number[], coeffField?: number): number[][]
  computePersistenceLandscape(pairs: PersistencePair[], level: number, evaluationPoints: number[]): number[]
  computePersistenceImage(pairs: PersistencePair[], resolution: number | [number, number], bounds: 'auto' | BoundsObject, sigma?: number, weightPower?: number): PersistenceImageResult

  // Zigzag Persistence
  computeZigzagPersistence(operations: ZigzagOperation[]): ZigzagPersistenceResult
  computeFilteredZigzagPersistence(operations: ZigzagOperation[]): FilteredZigzagPersistenceResult
  // Same contract, same output, FastZigzag conversion backend (Z/2 only, no representatives)
  computeZigzagPersistenceFast(operations: ZigzagOperation[]): ZigzagPersistenceResult
  computeFilteredZigzagPersistenceFast(operations: ZigzagOperation[]): FilteredZigzagPersistenceResult
}
```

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

- **Last measured release size (2026-09-05):** 1,040 KiB / 1,064,929 bytes (assertions and stack instrumentation are debug-only). Remeasure after a clean `BUILD_MODE=release` rebuild before quoting as current — later feature commits changed the binary.
- Includes the GUDHI-native paths in the Features table, Hera Wasserstein, and manual C++ implementations (the explicit Rips and greedy Wasserstein fallbacks, plus representations) — not all of GUDHI
- Optimized with `-O3` and size optimization flags
- Memory growth enabled for large datasets

### Performance

Measured 2026-08-28 against native packages — GUDHI 3.12.0 (Python/C++) and
ripser.py 0.6.15 — with all three run back to back in one session on the same
machine (Apple M2 Ultra, macOS 26.5.2, Node v24.4.0) on bit-identical datasets,
2 warmups + median of 5 runs. Full tables, methodology, and caveats:
[`benchmarks/RESULTS_COMPARISON.md`](benchmarks/RESULTS_COMPARISON.md).

Where tda-wasm stands (ratio = tda-wasm time / native time; **values > 1 mean tda-wasm is slower**). Rips construction is experimental and is listed only as a known gap — not a speed claim.

| Operation | vs native GUDHI |
|---|---:|
| Persistence image (20×20, 500 pairs) | **0.45x (faster)** |
| Persistence landscape (500 pairs) | ~1.2x (slower) |
| Alpha complex construction (3D, 500 pts) | ~1.6x (slower) |
| Persistence computation (PH on a Rips 2-skeleton; PH is GUDHI native) | ~3.3x (slower) |
| Cubical complex + persistence (100×100) | ~4.1x (slower) |
| Betti curve (200 pts) | ~4.6x (slower) |
| Bottleneck distance (500 pairs) | ~6.8x (slower) |
| Rips complex construction (200 pts) — known gap, issue 6 | ~104x (slower) |

(Ratios at the largest benchmarked size; release build with SIMD, no
assertions, native WASM exceptions.)

Wasserstein is now benchmarked but is deliberately left out of the table
above: the default WASM path is Hera's auction OT at a 0.01 relative-error
tolerance while GUDHI uses POT's exact OT, so the two are not solving quite the
same problem. Raw numbers are in the comparison report.

The honest summary: tda-wasm is the only way to run this toolkit
client-side in a browser; for batch computation on a machine you control,
native GUDHI or ripser is faster.

- **Computation:** All processing happens client-side, no server required
- **Browser Support:** Chrome 91+, Firefox 89+, Safari 16.4+, Edge 91+,
  Node engines >=18; CI tests Node 20 only (the release build uses WASM SIMD and native WASM exceptions)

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
│   ├── Ellipsoid Rips (src/geom)    │
│   ├── Ellipsoid Čech (src/geom)    │
│   ├── Wing Complex (src/geom, 2D)  │
│   ├── Box Filtration (src/geom)    │
│   ├── k-Fold Cover (src/geom)      │
│   ├── Witness Complex (src/geom)    │
│   ├── Bottleneck Distance (src/geom)│
│   ├── Cubical Complex (GUDHI)       │
│   ├── Persistent Cohomology (GUDHI) │
│   ├── Zigzag Persistence (GUDHI)    │
│   ├── Rips Complex (GUDHI)          │
│   ├── Rips fallback (manual)        │
│   ├── Wasserstein Distance (Hera)   │
│   ├── Wasserstein fallback (greedy) │
│   └── Representations (manual)      │
├─────────────────────────────────────┤
│   Geogram Delaunay PSM (BSD-3)      │
│   Weighted regular triangulation    │
└─────────────────────────────────────┘
```

### Geometry kernel

`src/geom/` holds the permissive geometry that used to come from CGAL:
minimal enclosing balls (Welzl), power spheres, weighted alpha filtration
values, the Čech complex, an exact bottleneck distance, farthest-point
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
Alpha, Čech, bottleneck, sampling and witness are pinned to fixtures generated
from the old CGAL-backed binary — see `test/native/`. The wing complex and the
box filtration have no such oracle (both are first public implementations);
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
├── third_party/                        # Vendored deps (Geogram, Hera)
└── alpha-complex-demo/                 # React demo app
```

## Common Use Cases

### 1. Shape Analysis

```typescript
// Detect topological features in point clouds (Rips is experimental)
const complex = gudhi.computeRipsComplex(pointCloud, 3, 1.0);
const persistence = gudhi.computePersistence(complex.simplices);

// Count loops and voids
const loops = persistence.pairsByDimension[1] || 0;
const voids = persistence.pairsByDimension[2] || 0;
```

### 2. Image Processing

```typescript
// Analyze grayscale image topology
const persistence = gudhi.computeCubicalPersistence2D(imageData, width, height);

// Count classes alive at each filtration value (intervals are [birth, death))
const filtration = Array.from({length: 256}, (_, i) => i);
const betti = filtration.map(value => {
  const byDimension = [];
  for (const pair of persistence.pairs) {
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
  persistence.pairs,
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
const diagram1 = gudhi.computePersistence(complex1.simplices);
const diagram2 = gudhi.computePersistence(complex2.simplices);

// Bottleneck distance (stable metric)
const similarity = gudhi.computeBottleneckDistance(
  diagram1.pairs,
  diagram2.pairs
);
```

## Contributing

Contributions welcome! Areas of interest:

- Additional GUDHI algorithms
- Performance optimizations
- Visualization tools
- Documentation improvements
- Example applications

## References

- [GUDHI Library](https://gudhi.inria.fr/) - Original C++ library
- [Emscripten](https://emscripten.org/) - C++ to WebAssembly compiler
- [Geogram](https://github.com/BrunoLevy/geogram) - Delaunay triangulation (PSM)
- [Persistent Homology](https://en.wikipedia.org/wiki/Persistent_homology) - Theory background

## License

**MIT** — see the LICENSE file.

Earlier releases (v0.1.x) were GPL-3.0-or-later because the binary statically
linked CGAL's GPL dD Triangulations package. CGAL has been replaced: the
weighted triangulation now comes from the BSD-licensed Geogram Delaunay PSM,
and the remaining geometry (min enclosing balls, alpha filtration values,
Čech complex, 2D wing complex, bottleneck distance, farthest-point
subsampling and the weak witness complex) is original MIT code in `src/geom/`. No CGAL header is
included or compiled. Full attribution for all bundled libraries is in
[THIRD_PARTY_LICENSES.md](THIRD_PARTY_LICENSES.md).
