# Engine routing: before and after (2026-10-05)

Every public method that the engine routing changed (docs/DEVELOPMENT_HISTORY.md, "Engine
routing" and "Persistence of explicit complexes"), timed on a build from
before the routing and on the routed build, with the same inputs; the peak
wasm memory of each call; the module size. A removed method is timed against
its replacement, named in the row.

## Builds and machine

- **Before:** `feat/engine-routing` at `a1794308` (both merges, nothing
  routed yet; `test/fixtures/engine_routing/oracle.json` was recorded from
  this build). `dist/persistent_cohomology.wasm` 1,366,224 bytes, plus the
  separate Rust module `dist/rs/tda_core_wasm_bg.wasm` 215,312 bytes.
- **After:** the routed tree with the Step 5 build script,
  `dist/persistent_cohomology.wasm` 1,588,901 bytes (sha256
  `3d0f2b40f61b0baeac3044f6b770999c7b95402284abde18085770dd760617ec`).
- Emscripten 4.0.15 for both, Rust 1.98.1 for the after build; Node v24.4.0;
  Apple M2 Ultra (16 performance cores), macOS 26.6.2, with other work
  running (load average 13 to 28 during the timing run; every call is
  single-threaded).

## How it was measured

    git worktree add ../before a1794308 && (cd ../before && npm ci && npm run build)
    node benchmarks/engine_routing/bench.mjs ../before/dist dist     # -> results.json
    benchmarks/engine_routing/run_memory.sh ../before/dist dist > benchmarks/engine_routing/memory.jsonl
    node benchmarks/engine_routing/report.mjs                        # the tables below

- **Timings** (`bench.mjs`): one Node process, one instance of each build.
  Inputs are built once, in plain JS, outside the timers (seeded generators
  in `cases.mjs`). Only the method call is timed, with its own result
  conversion. Per case: 2 warmups (1 for a call over a second), then 7
  rounds (3 for a call over a second) alternating which build goes first;
  minimum and median.
- **Same answer first.** Before timing, each row's two results are compared:
  the same multiset of pairs, value for value; the removed float32 Ripser
  methods against the after-build's doubles rounded to float32 (with a
  finite threshold Ripser compares in float, so there the routing oracle
  test is the check); the Wasserstein rows exact <= Hera <= 1.01 x exact;
  the bottleneck and greedy rows the identical value; the complexes the same
  simplices and values; Betti numbers and curves equal.
- **Memory** (`memory.mjs`): a fresh process per case and build. Wasm linear
  memory never shrinks, so its size after the call is the call's peak. Both
  builds start at 16.2 / 16.3 MiB: a row at that value means the call fit in
  the initial memory. The handle row includes the complex the handle holds.

## Timings

| Case | Before: method | After: method | Rounds | Before ms, min (median) | After ms, min (median) | Before / after (min) |
|---|---|---|---:|---:|---:|---:|
| rips 2D n=200 complete H0-H1, vs GUDHI | `computeRipsComplexPersistence(pts, 2, Infinity, 2)` | `computeRipsPersistence(pts, 2, 1)` | 3 | 5,196 (5,210) | 0.94 (1.03) | 5,517 |
| rips 2D n=200 complete H0-H1, vs Ripser | `computeRipsPersistenceRipser(pts, 2, 1)` | `computeRipsPersistence(pts, 2, 1)` | 7 | 6.58 (6.78) | 0.79 (0.87) | 8.28 |
| rips 2D n=1000 t=0.1 H0-H1, vs GUDHI | `computeRipsComplexPersistence(pts, 2, 0.1, 2)` | `computeRipsPersistence(pts, 2, 1, 0.1)` | 7 | 333.3 (335.5) | 2.01 (2.04) | 166 |
| rips 2D n=1000 t=0.1 H0-H1, vs Ripser | `computeRipsPersistenceRipser(pts, 2, 1, 0.1)` | `computeRipsPersistence(pts, 2, 1, 0.1)` | 7 | 14.0 (14.2) | 2.00 (2.12) | 7.00 |
| rips 3D sphere n=400 t=0.5 H0-H2, vs GUDHI | `computeRipsComplexPersistence(pts, 3, 0.5, 3)` | `computeRipsPersistence(pts, 3, 2, 0.5)` | 7 | 372.4 (382.5) | 1.07 (1.15) | 349 |
| rips 3D sphere n=400 t=0.5 H0-H2, vs Ripser | `computeRipsPersistenceRipser(pts, 3, 2, 0.5)` | `computeRipsPersistence(pts, 3, 2, 0.5)` | 7 | 19.3 (19.4) | 1.02 (1.11) | 18.9 |
| rips matrix n=300 complete H0-H1, vs Ripser | `computeRipsPersistenceRipserFromDistanceMatrix(D, 300, 1)` | `computeRipsPersistenceFromDistanceMatrix(D, 300, 1)` | 7 | 22.7 (23.3) | 2.57 (2.72) | 8.83 |
| rips complex n=100 complete k=2 (Manual) | `computeRipsComplexManual(pts, 2, Infinity, 2)` | `computeRipsComplex(pts, 2, Infinity, 2)` | 7 | 188.9 (193.2) | 186.5 (189.9) | 1.01 |
| rips complex from matrix n=100 k=2 (Manual) | `computeRipsComplexFromDistanceMatrixManual(D, 100, Infinity, 2)` | `computeRipsComplexFromDistanceMatrix(D, 100, Infinity, 2)` | 7 | 184.3 (189.9) | 185.9 (187.6) | 0.99 |
| rips complex + persistence n=200 k=2 | `computeRipsComplexPersistence(pts, 2, Infinity, 2)` | `computeRipsPipeline(pts, 2, Infinity, 2, 2, { withSimplices: true })` | 3 | 4,813 (4,898) | 659.3 (961.5) | 7.30 |
| ripser representatives n=200 H0-H1 | `computeRipsPersistenceRipserWithRepresentatives(pts, 2, 1) (float)` | `computeRipsPersistenceRipserWithRepresentatives(pts, 2, 1) (double)` | 7 | 8.72 (8.77) | 8.74 (8.83) | 1.00 |
| cubical 2D T 256x256 | `computeCubicalPersistence2D(img, 256, 256, 2)` | `computeCubicalPersistence2D(img, 256, 256)` | 7 | 78.9 (86.0) | 4.15 (4.38) | 19.0 |
| cubical 2D V 256x256 | `computeCubicalPersistenceFromVertices2D(img, 256, 256)` | same | 7 | 17.4 (17.9) | 4.17 (4.33) | 4.17 |
| cubical 2D T 1024x1024 | `computeCubicalPersistence2D(img, 1024, 1024, 2)` | `computeCubicalPersistence2D(img, 1024, 1024)` | 3 | 2,179 (2,295) | 75.5 (86.7) | 28.9 |
| cubical 2D V 1024x1024 | `computeCubicalPersistenceFromVertices2D(img, 1024, 1024)` | same | 7 | 362.1 (395.5) | 69.8 (80.7) | 5.19 |
| cubical 3D T 64^3 Z/2 | `computeCubicalPersistence([64, 64, 64], vol, 2)` | same | 3 | 1,242 (1,321) | 197.5 (224.8) | 6.29 |
| cubical 3D T 64^3 Z/3 | `computeCubicalPersistence([64, 64, 64], vol, 3)` | same | 3 | 1,405 (1,447) | 238.0 (238.9) | 5.90 |
| cubical 2D T 1024x1024 (Flat) | `computeCubicalPersistenceFlat([1024, 1024], img, 2)` | `computeCubicalPersistence([1024, 1024], img, 2)` | 3 | 2,287 (2,336) | 83.3 (108.1) | 27.5 |
| cubical 2D V 1024x1024 (Flat) | `computeCubicalPersistenceFromVertices2DFlat(img, 1024, 1024)` | `computeCubicalPersistenceFromVertices2D(img, 1024, 1024)` | 7 | 313.0 (330.9) | 70.4 (74.8) | 4.45 |
| bottleneck n=m=200 | `computeBottleneckDistance(a, b)` | same | 7 | 12.8 (13.2) | 0.35 (0.43) | 36.6 |
| wasserstein q=1 n=m=200 | `computeWassersteinDistance(a, b, 1) (Hera, 1%)` | `computeWassersteinDistance(a, b, 1) (exact)` | 7 | 8.86 (9.22) | 0.84 (0.90) | 10.6 |
| wasserstein q=2 n=m=200 | `computeWassersteinDistance(a, b, 2) (Hera, 1%)` | `computeWassersteinDistance(a, b, 2) (exact)` | 7 | 26.5 (26.7) | 0.87 (0.92) | 30.4 |
| bottleneck n=m=1000 | `computeBottleneckDistance(a, b)` | same | 7 | 486.3 (489.8) | 9.67 (10.0) | 50.3 |
| wasserstein q=1 n=m=1000 | `computeWassersteinDistance(a, b, 1) (Hera, 1%)` | `computeWassersteinDistance(a, b, 1) (exact)` | 7 | 95.2 (101.7) | 25.3 (28.3) | 3.76 |
| wasserstein q=2 n=m=1000 | `computeWassersteinDistance(a, b, 2) (Hera, 1%)` | `computeWassersteinDistance(a, b, 2) (exact)` | 7 | 315.2 (317.7) | 27.0 (28.8) | 11.7 |
| bottleneck n=m=2000 | `computeBottleneckDistance(a, b)` | same | 3 | 1,989 (1,992) | 29.5 (30.2) | 67.3 |
| wasserstein q=1 n=m=2000 | `computeWassersteinDistance(a, b, 1) (Hera, 1%)` | `computeWassersteinDistance(a, b, 1) (exact)` | 7 | 326.4 (329.9) | 117.2 (125.4) | 2.78 |
| wasserstein q=2 n=m=2000 | `computeWassersteinDistance(a, b, 2) (Hera, 1%)` | `computeWassersteinDistance(a, b, 2) (exact)` | 3 | 1,119 (1,146) | 122.6 (125.6) | 9.12 |
| wasserstein greedy q=Infinity n=m=1000 | `computeWassersteinDistanceGreedy(a, b, Infinity)` | same | 7 | 474.8 (480.5) | 10.1 (10.5) | 46.8 |
| alpha 3D n=10000 complex + persistence | `computeAlphaComplexPersistence(pts)` | `computeWeightedAlphaPipeline(pts, undefined, 2, { withSimplices: true })` | 3 | 1,015 (1,074) | 131.3 (133.3) | 7.73 |
| computePersistence Rips n=100 (166,750 simplices) | `computePersistence(simplices)` | same | 7 | 290.0 (296.0) | 258.4 (261.1) | 1.12 |
| computePersistence Rips n=100 Z/46337 | `computePersistence(simplices, 46337)` | same | 3 | 1,012 (1,013) | 259.9 (266.5) | 3.89 |
| computePersistenceFlat Rips n=100 | `computePersistenceFlat(flat)` | same | 7 | 115.9 (120.8) | 81.9 (89.2) | 1.42 |
| computeBettiCurve Rips n=100, 8 values | `computeBettiCurve(simplices, values)` | same | 7 | 264.3 (269.5) | 238.8 (242.7) | 1.11 |
| computeBettiNumbers Rips n=100 at 0.3 | `computeBettiNumbers(simplices, 0.3)` | same | 7 | 158.3 (160.7) | 163.3 (166.3) | 0.97 |
| Rips handle n=200 k=2: persistence() | `handle.persistence(2)` | same | 3 | 900.7 (974.8) | 441.7 (477.3) | 2.04 |
| computeRipsPipeline n=200 complete k=2 | `computeRipsPipeline(pts, 2, Infinity, 2)` | same | 3 | 1,044 (1,080) | 688.9 (732.3) | 1.52 |
| computeCechPipeline sphere n=150 r<=0.5 k=3 | `computeCechPipeline(pts, 3, 0.5, 3)` | same | 7 | 234.1 (241.5) | 216.5 (217.9) | 1.08 |
| computeEllipsoidRipsPipeline circle n=300 k=2 | `computeEllipsoidRipsPipeline(pts, 2, 8, 2, 2, 0.6)` | same | 7 | 57.8 (61.2) | 42.9 (43.6) | 1.35 |
| computeEllipsoidCechPipeline circle n=120 k=2 | `computeEllipsoidCechPipeline(pts, 2, 8, 2, 2, 0.6)` | same | 7 | 16.7 (16.9) | 16.1 (16.3) | 1.04 |
| computeWingPipeline circle n=200 | `computeWingPipeline(pts, 1/3, pi/2, 6, 2, 0.6)` | same | 7 | 85.2 (89.1) | 67.1 (69.8) | 1.27 |
| computeBoxFiltrationPipeline circle n=100 | `computeBoxFiltrationPipeline(pts, 2, 0.05, 0.5, 20, 2, false)` | same | 7 | 116.9 (126.4) | 99.3 (101.6) | 1.18 |
| computeKFoldCoverPipeline n=40 k=2 | `computeKFoldCoverPipeline(pts, 2, undefined, 3)` | same | 7 | 10.6 (10.8) | 10.3 (10.6) | 1.03 |

## Peak wasm memory

| Case | Before: peak MiB | After: peak MiB |
|---|---:|---:|
| rips 2D n=200 complete H0-H1, vs GUDHI | 469.8 | 16.3 |
| rips 2D n=200 complete H0-H1, vs Ripser | 16.2 | 16.3 |
| rips 2D n=1000 t=0.1 H0-H1, vs GUDHI | 40.4 | 16.3 |
| rips 2D n=1000 t=0.1 H0-H1, vs Ripser | 16.2 | 16.3 |
| rips 3D sphere n=400 t=0.5 H0-H2, vs GUDHI | 23.4 | 16.3 |
| rips 3D sphere n=400 t=0.5 H0-H2, vs Ripser | 16.2 | 16.3 |
| rips matrix n=300 complete H0-H1, vs Ripser | 16.2 | 16.3 |
| rips complex n=100 complete k=2 (Manual) | 16.2 | 16.3 |
| rips complex from matrix n=100 k=2 (Manual) | 16.2 | 16.3 |
| rips complex + persistence n=200 k=2 | 469.8 | 212.3 |
| ripser representatives n=200 H0-H1 | 16.2 | 16.3 |
| cubical 2D T 256x256 | 16.2 | 16.3 |
| cubical 2D V 256x256 | 16.2 | 16.3 |
| cubical 2D T 1024x1024 | 207.9 | 49.3 |
| cubical 2D V 1024x1024 | 152.4 | 49.3 |
| cubical 3D T 64^3 Z/2 | 88.6 | 44.6 |
| cubical 3D T 64^3 Z/3 | 88.6 | 75.9 |
| cubical 2D T 1024x1024 (Flat) | 181.3 | 49.3 |
| cubical 2D V 1024x1024 (Flat) | 152.4 | 49.3 |
| bottleneck n=m=200 | 16.2 | 16.3 |
| wasserstein q=1 n=m=200 | 16.2 | 16.3 |
| wasserstein q=2 n=m=200 | 16.2 | 16.3 |
| bottleneck n=m=1000 | 28.1 | 16.3 |
| wasserstein q=1 n=m=1000 | 16.2 | 35 |
| wasserstein q=2 n=m=1000 | 16.2 | 35 |
| bottleneck n=m=2000 | 111.3 | 16.3 |
| wasserstein q=1 n=m=2000 | 16.2 | 138.2 |
| wasserstein q=2 n=m=2000 | 16.2 | 138.2 |
| wasserstein greedy q=Infinity n=m=1000 | 28.1 | 16.3 |
| alpha 3D n=10000 complex + persistence | 42.1 | 23.4 |
| computePersistence Rips n=100 (166,750 simplices) | 70 | 40.5 |
| computePersistence Rips n=100 Z/46337 | 70 | 40.5 |
| computePersistenceFlat Rips n=100 | 58.3 | 33.8 |
| computeBettiCurve Rips n=100, 8 values | 58.3 | 40.5 |
| computeBettiNumbers Rips n=100 at 0.3 | 16.2 | 16.3 |
| Rips handle n=200 k=2: persistence() | 434 | 212.3 |
| computeRipsPipeline n=200 complete k=2 | 434 | 212.3 |
| computeCechPipeline sphere n=150 r<=0.5 k=3 | 28.1 | 23.4 |
| computeEllipsoidRipsPipeline circle n=300 k=2 | 28.1 | 16.3 |
| computeEllipsoidCechPipeline circle n=120 k=2 | 16.2 | 16.3 |
| computeWingPipeline circle n=200 | 28.1 | 16.3 |
| computeBoxFiltrationPipeline circle n=100 | 33.8 | 23.4 |
| computeKFoldCoverPipeline n=40 k=2 | 16.2 | 16.3 |

## Module size

| File | Before, bytes (gzip -9, brotli -q 11) | After, bytes (gzip -9, brotli -q 11) |
|---|---:|---:|
| `persistent_cohomology.wasm` | 1,366,224 (481,888, 352,019) | 1,588,901 (571,178, 424,860) |
| `rs/tda_core_wasm_bg.wasm` (+ 9,234 B of JS glue) | 215,312 (80,786, 64,573) | removed |
| Wasm in total | 1,581,536 (562,674, 416,592) | 1,588,901 (571,178, 424,860) |

The commutative-ladder module (`dist/ladder/`, 179,413 bytes) is separate and
unchanged.

## Reading the tables

- The Rips rows "vs GUDHI" time the removed `computeRipsComplexPersistence`,
  which built GUDHI's simplex tree, converted it to JS objects and reduced it
  (also reporting the never-dying classes of the truncated complex), against
  `computeRipsPersistence`, which returns the diagram up to `maxDim` and
  builds no complex. Who needs the complex too gets it from
  `computeRipsPipeline(..., { withSimplices: true })` (row "rips complex +
  persistence"). The rows "vs Ripser" compare the removed float32 Ripser
  methods with the Rust core's doubles.
- The explicit-complex rows (`computePersistence*`, the Betti functions, the
  pipelines and the handle) are dominated by building the simplex tree and,
  for the simplex-list methods, by converting the JS list through embind;
  neither changed. `computeBettiNumbers` is the one routed method that is
  slower: 3% here (5 ms); -2% to +11% over six pairs of separate
  single-instance processes. It
  reduces only the subcomplex at the value, 3 ms in either build; the rest is
  the list conversion and the new validation pass over every simplex (2 ms
  for 166,750 simplices).
- `computePersistence` over Z/46337 lost GUDHI's field set-up (its
  `Field_Zp::init` is quadratic in the prime, about 0.7 s here).
- The exact Wasserstein solver holds the dense transport problem: 35 MiB at
  n = m = 1000 and 138 MiB at 2000, where Hera's auction stayed in the
  initial memory; above 2^24 arcs (about 4,095 points a side) it refuses
  (WASM_HONESTY.md, "Wasserstein: size limit").
- H1 of a volume over Z/p (p > 2) is a cohomology reduction in the Rust core:
  76 MiB against 45 MiB over Z/2 for 64^3.
