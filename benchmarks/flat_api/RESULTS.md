# The flat API: timings before and after, and against Python

Measured 2026-10-05 with the comparison harness of branch
`bench/python-comparison` (db3889f9, `benchmarks/python_comparison/`),
patched by [`python_comparison.patch`](python_comparison.patch): adapter
rows for the flat API (the builders' typed results; `computePersistence`
and the Betti functions given the flat complex; `:typed` rows that pass
Float64Array input; the volume-optimal-cycle rows, whose callee still takes
`Simplex[]`, call `materialize()` inside the timer) and result readers in
`js_worker.mjs` that accept both API shapes. The harness's protocol is
unchanged: each library's bare call on the same inputs (written once by
`gen_inputs.py`), Python and wasm rounds alternating within a run, 2 warmup
calls (1 above 1 s) and 7 timed calls (3 above 3 s), min and median, both
answers compared outside the timer.

| Run | Build | wasm sha256 | Started - finished | 1-min load |
|---|---|---|---|---|
| before | `feat/engine-routing` 3580c3c8 (the object API and its `*Flat` twins) | 3d0f2b40f61b | 07:06 - 07:28 | 9.9 - 51.4 |
| after | this branch, step 2 (a build of the working tree before edits that touch no measured path: the raw `computeWeightedAlphaComplex3D` export restored for the bundled demos; comments, docs and scripts) | c32ab401167f | 07:28 - 07:45 | 6.7 - 18.7 |

Apple M2 Ultra (24 cores), macOS 26.6.2, Node v24.4.0; Python 3.13.4,
NumPy 2.1.3, GUDHI 3.12.0, HomCloud 5.4.0, single-threaded BLAS. Other agents'
builds and benchmarks were running on the machine during both runs, more of
them during the before run. Each ratio compares two sides of the same run
(rounds alternate), so it is the load-robust number; the before and after
times come from two runs 20 minutes apart. Methods this branch did not change
moved between the runs by 1% to 25% in ratio: 1-3% for the k-fold handle and
Pipeline (1.3-1.6 s calls), up to 25% for the Ripser representative methods
(0.68 -> 0.75 and 0.61 -> 0.76 on 200 and 1,000 points, 0.51 -> 0.62 and
0.74 -> 0.72 on the matrices).

## Headline

Median milliseconds; in parentheses the ratio Python median / tda-wasm median
of the same run (> 1 = tda-wasm faster). S and L are the harness's sizes:
Rips 200 points (edge <= 0.7, simplices up to dim 3, 59,660 simplices) and
2,000 points (edge <= 0.3, 2,185,446 simplices) of a noisy torus in R^3, and
their distance matrices; `computePersistence` and the Betti functions take
those two complexes as input (Betti numbers at the median value, the curve on
100 / 1,000 grid values in 4 dimensions); cubical 64x64 and 512x512 images, 16^3 and 64^3 volumes;
alpha 300 and 100,000 points; k-fold 100 and 1,000 points (k = 3); VOC 200 and
5,000 points (alpha complex + the cycle of the most persistent H2 pair). The
Python calls: GUDHI `RipsComplex(...).create_simplex_tree(3)` +
`list(get_filtration())` (Rips, matrix Rips), the same + persistence
(Pipeline), the tree alone (Handle), `SimplexTree` + `insert_batch` +
`compute_persistence` (+ `betti_numbers()` on the prefix, +
`representations.BettiCurve`), `CubicalComplex(top_dimensional_cells).all_cells()`
(the values in grid order; ours also sorts the cells into filtration order and
returns their positions and dimensions), `AlphaComplex` with
`precision='fast'` + its filtration list, the `rhomboidtiling` C++ CLI for
k-fold, HomCloud's PH trees for the volume-optimal cycle.

| Method | Size | Python median (before / after run) | Before: object form | Before: `*Flat` twin | After |
|---|---|---:|---:|---:|---:|
| `computeRipsComplex` | S | 16.7 / 17.1 | 70.5 (0.24x) | 10.3 (1.62x) | 2.32 (7.40x) |
| `computeRipsComplex` | L | 1,218 / 961 | 3,677 (0.33x) | 732 (1.66x) | 88.4 (10.87x) |
| `computeRipsComplexFromDistanceMatrix` | S | 15.8 / 16.6 | 72.9 (0.22x) |  | 2.24 (7.44x) |
| `computeRipsComplexFromDistanceMatrix` | L | 1,234 / 993 | 3,483 (0.35x) |  | 99.0 (10.03x) |
| `computeRipsPipeline` | S | 31.8 / 32.6 | 29.6 (1.07x) |  | 7.51 (4.34x) |
| `computeRipsPipeline` | L | 2,684 / 1,987 | 2,010 (1.33x) |  | 312 (6.38x) |
| `computeRipsPipeline(..., { withSimplices: true })` | S | 40.5 / 43.3 | 33.6 (1.21x) |  | 7.79 (5.55x) |
| `computeRipsPipeline(..., { withSimplices: true })` | L | 3,094 / 2,583 | 2,316 (1.34x) |  | 349 (7.40x) |
| `buildRipsComplexHandle` | S | 2.17 / 2.17 | 2.25 (0.96x) |  | 1.81 (1.19x) |
| `buildRipsComplexHandle` | L | 80.4 / 74.4 | 83.8 (0.96x) |  | 56.9 (1.31x) |
| `computePersistence` | S | 50.7 / 45.5 | 105 (0.48x) | 42.2 (1.20x) | 10.3 (4.43x) |
| `computePersistence` | L | 3,173 / 3,114 | 5,054 (0.63x) | 2,822 (1.12x) | 454 (6.86x) |
| `computeBettiNumbers` | S | 20.8 / 18.9 | 77.4 (0.27x) |  | 8.83 (2.14x) |
| `computeBettiNumbers` | L | 1,249 / 1,195 | 3,433 (0.36x) |  | 391 (3.06x) |
| `computeBettiCurve` | S | 103 / 95.0 | 99.6 (1.04x) |  | 10.2 (9.29x) |
| `computeBettiCurve` | L | 5,889 / 5,318 | 6,227 (0.95x) |  | 456 (11.67x) |
| `computeCubicalComplex2D` | S | 1.74 / 1.73 | 16.0 (0.11x) |  | 0.39 (4.43x) |
| `computeCubicalComplex2D` | L | 70.8 / 67.2 | 1,150 (0.06x) |  | 22.4 (3.00x) |
| `computeCubicalComplex` (3D) | S | 2.14 / 2.19 | 35.0 (0.06x) |  | 0.58 (3.74x) |
| `computeCubicalComplex` (3D) | L | 103 / 108 | 2,417 (0.04x) |  | 36.8 (2.93x) |
| `computeWeightedAlphaComplex` | S | 6.35 / 6.66 | 34.7 (0.18x) | 5.85 (1.08x) | 2.93 (2.27x) |
| `computeWeightedAlphaComplex` | L | 5,523 / 5,416 | 4,278 (1.29x) | 1,489 (3.71x) | 1,437 (3.77x) |
| `computeKFoldCoverComplex` | S | 554 / 557 | 147 (3.77x) | 99.2 (5.58x) | 97.7 (5.70x) |
| `computeKFoldCoverComplex` | L | 8,054 / 7,875 | 2,018 (3.99x) | 1,458 (5.52x) | 1,394 (5.65x) |
| `computeVolumeOptimalCycle` (alpha + VOC) | S | 19.7 / 18.5 | 22.4 (0.88x) |  | 15.8 (1.18x) |
| `computeVolumeOptimalCycle` (alpha + VOC) | L | 1,017 / 968 | 790 (1.29x) |  | 600 (1.61x) |

What the rows show:

- Every method this branch changed is faster than its Python counterpart in
  these runs: the Rips builders 7.4x to 10.9x, the Rips Pipeline 4.3x to
  7.4x, `computePersistence` 4.4x and 6.9x, the Betti numbers 2.1x and
  3.1x, the Betti curve 9.3x and 11.7x, the cubical cells 2.9x to 4.5x,
  weighted alpha 2.3x and 3.8x, k-fold 5.7x (against the C++ reference); the
  Rips handle 1.2x and 1.3x against GUDHI's tree alone (kept in C++). Their
  object forms before ran at 0.04x to 1.3x (k-fold 3.8x and 4.0x), the
  `*Flat` twins at 1.1x to 1.7x (alpha 3.7x at 100,000 points; k-fold 5.6x
  and 5.5x).
- The Rips builders from points and from a matrix: 42x and 35x faster than
  the object form at 2,000 points (3,677 -> 88.4 ms; 3,483 -> 99.0 ms) and
  8x faster than the `*Flat` twin, which still built GUDHI's tree.
- `computePersistence`: 11x faster than the object form at 2.2 million
  simplices, 6x faster than `computePersistenceFlat` (validation, order
  and facets by the Rust core instead of a simplex tree).
- Betti numbers and curves: one reduction each. The curve went from 6,227 to
  456 ms (1,000 grid values, 4 dimensions); the numbers from 3,433 to 391 ms (it validates
  the whole complex, then reduces the prefix).
- Cubical cells: 41x to 66x faster than the object form; against GUDHI's
  `all_cells()`, which returns the values unsorted, 2.9x to 4.5x.
- Weighted alpha and k-fold: the object form now costs what the `*Flat`
  twin cost, within the run-to-run noise (the twin's arrays are the result);
  their builders are unchanged.
- The volume-optimal cycle still takes `Simplex[]`; its own code is
  unchanged. With the alpha complex reaching it through `materialize()`
  inside the timer (the object form's embind conversion before), the row is
  22.4 -> 15.8 ms and 790 -> 600 ms.

## Objects on request

`node --expose-gc materialize_cost.mjs <dist> <python_comparison/data>`,
after the runs (load 7.7), min / median of 7 calls:

| Complex | `materialize(complex)` | `flatten(objects)` | `materialize(pairs)` | `computePersistence` |
|---|---:|---:|---:|---:|
| 59,660 simplices (33,543 pairs) | 0.7 / 0.8 ms | 0.8 / 1.2 ms | 0.3 / 0.3 ms | 9.9 / 10.1 ms |
| 2,185,446 simplices (1,512,319 pairs) | 148 / 160 ms | 56.0 / 58.8 ms | 86.7 / 92.4 ms | 426 / 442 ms |

A consumer that needs `Simplex[]` from the 2,000-point Rips complex pays
88.4 ms (median, `computeRipsComplex`) plus 148 ms (min, `materialize()`),
against 3,677 ms (median) for the object API before and 961 ms (median) for
GUDHI's Python filtration list.

## Module size

`persistent_cohomology.wasm` (the committed build, with the raw alpha export
restored): 1,588,901 -> 1,662,717 bytes (gzip -9
571,178 -> 597,300; brotli -q 11 424,860 -> 439,522), the Rust complex
engines added while GUDHI's simplex tree stays for the other builders.
`dist/persistent_cohomology.js`: 150,550 -> 136,031 bytes.

## Every row

`python compare.py results/before-3580c3c8.json results/after-flat-api.json --json results.json`
(raw run files are not kept; [`results.json`](results.json) has every row's
min, median and ratio, and each run's meta). DIS rows disagree in both runs
for reasons the harness's RESULTS.md investigated (alpha values up to 2.8e-9
off GUDHI's 'fast' and 'safe' on near-flat hull simplices, k-fold vertex radii
against CGAL's exact constructions); their counts and digests did not change.

| group | ours | Python | before min / median | after min / median | Python median (before / after) | ratio before -> after | agree |
|---|---|---|---:|---:|---:|---:|---|
| alpha.L | `buildWeightedAlphaComplexHandle` | gudhi.alpha.fast.tree | 1,223 / 1,260 | 1,165 / 1,232 | 3,186 / 3,213 | 2.53 -> 2.61 | DIS / DIS |
| alpha.L | `buildWeightedAlphaComplexHandle` | gudhi.alpha.safe.tree | 1,223 / 1,260 | 1,165 / 1,232 | 5,827 / 5,846 | 4.62 -> 4.74 | DIS / DIS |
| alpha.L | `computeWeightedAlphaComplex` | gudhi.alpha.fast.filtration | 4,174 / 4,278 | 1,413 / 1,437 | 5,523 / 5,416 | 1.29 -> 3.77 | DIS / DIS |
| alpha.L | `computeWeightedAlphaComplex` | gudhi.alpha.safe.filtration | 4,174 / 4,278 | 1,413 / 1,437 | 8,062 / 8,052 | 1.88 -> 5.60 | DIS / DIS |
| alpha.L | `computeWeightedAlphaComplex:typed` | gudhi.alpha.fast.filtration | - | 1,386 / 1,438 | 5,523 / 5,416 | - -> 3.77 | DIS / DIS |
| alpha.L | `computeWeightedAlphaComplex:typed` | gudhi.alpha.safe.filtration | - | 1,386 / 1,438 | 8,062 / 8,052 | - -> 5.60 | DIS / DIS |
| alpha.L | `computeWeightedAlphaComplexFlat` | gudhi.alpha.fast.filtration | 1,452 / 1,489 | - | 5,523 / - | 3.71 -> - | DIS / - |
| alpha.L | `computeWeightedAlphaComplexFlat` | gudhi.alpha.safe.filtration | 1,452 / 1,489 | - | 8,062 / - | 5.41 -> - | DIS / - |
| alpha.L | `computeWeightedAlphaPipeline` | gudhi.alpha.fast.persistence | 1,761 / 1,925 | 1,758 / 1,866 | 7,820 / 8,117 | 4.06 -> 4.35 | ok / ok |
| alpha.L | `computeWeightedAlphaPipeline` | gudhi.alpha.safe.persistence | 1,761 / 1,925 | 1,758 / 1,866 | 11,484 / 10,772 | 5.97 -> 5.77 | DIS / DIS |
| alpha.L | `computeWeightedAlphaPipeline:withSimplices` | gudhi.alpha.fast.filtration+persistence | 2,063 / 2,113 | 1,929 / 2,014 | 9,099 / 8,693 | 4.31 -> 4.32 | DIS / DIS |
| alpha.L | `computeWeightedAlphaPipeline:withSimplices` | gudhi.alpha.safe.filtration+persistence | 2,063 / 2,113 | 1,929 / 2,014 | 11,648 / 11,556 | 5.51 -> 5.74 | DIS / DIS |
| alpha.S | `buildWeightedAlphaComplexHandle` | gudhi.alpha.fast.tree | 2.81 / 5.54 | 2.78 / 2.85 | 4.46 / 4.23 | 0.80 -> 1.48 | DIS / DIS |
| alpha.S | `buildWeightedAlphaComplexHandle` | gudhi.alpha.safe.tree | 2.81 / 5.54 | 2.78 / 2.85 | 9.34 / 9.20 | 1.68 -> 3.22 | DIS / DIS |
| alpha.S | `computeWeightedAlphaComplex` | gudhi.alpha.fast.filtration | 15.95 / 34.70 | 2.85 / 2.93 | 6.35 / 6.66 | 0.18 -> 2.27 | DIS / DIS |
| alpha.S | `computeWeightedAlphaComplex` | gudhi.alpha.safe.filtration | 15.95 / 34.70 | 2.85 / 2.93 | 11.76 / 11.48 | 0.34 -> 3.92 | DIS / DIS |
| alpha.S | `computeWeightedAlphaComplex:typed` | gudhi.alpha.fast.filtration | - | 2.81 / 2.91 | 6.35 / 6.66 | - -> 2.29 | DIS / DIS |
| alpha.S | `computeWeightedAlphaComplex:typed` | gudhi.alpha.safe.filtration | - | 2.81 / 2.91 | 11.76 / 11.48 | - -> 3.94 | DIS / DIS |
| alpha.S | `computeWeightedAlphaComplexFlat` | gudhi.alpha.fast.filtration | 2.98 / 5.85 | - | 6.35 / - | 1.09 -> - | DIS / - |
| alpha.S | `computeWeightedAlphaComplexFlat` | gudhi.alpha.safe.filtration | 2.98 / 5.85 | - | 11.76 / - | 2.01 -> - | DIS / - |
| alpha.S | `computeWeightedAlphaPipeline` | gudhi.alpha.fast.persistence | 3.33 / 4.58 | 3.18 / 3.23 | 7.02 / 7.59 | 1.53 -> 2.35 | ok / ok |
| alpha.S | `computeWeightedAlphaPipeline` | gudhi.alpha.safe.persistence | 3.33 / 4.58 | 3.18 / 3.23 | 12.25 / 12.20 | 2.68 -> 3.77 | ok / ok |
| alpha.S | `computeWeightedAlphaPipeline:withSimplices` | gudhi.alpha.fast.filtration+persistence | 3.51 / 7.09 | 3.25 / 3.37 | 8.65 / 9.00 | 1.22 -> 2.67 | DIS / DIS |
| alpha.S | `computeWeightedAlphaPipeline:withSimplices` | gudhi.alpha.safe.filtration+persistence | 3.51 / 7.09 | 3.25 / 3.37 | 13.60 / 13.08 | 1.92 -> 3.88 | DIS / DIS |
| cubical_T2d.L | `computeCubicalPersistence2D` | gudhi.cubical.T | 70.66 / 91.19 | 59.61 / 64.91 | 1,203 / 1,161 | 13.20 -> 17.89 | ok / ok |
| cubical_T2d.L | `computeCubicalPersistence2D` | tcripser.T | 70.66 / 91.19 | 59.61 / 64.91 | 128.7 / 126.1 | 1.41 -> 1.94 | ok / ok |
| cubical_T2d.L | `computeCubicalPersistence2D:typed` | gudhi.cubical.T | 67.95 / 74.26 | 60.61 / 62.89 | 1,203 / 1,161 | 16.20 -> 18.46 | ok / ok |
| cubical_T2d.L | `computeCubicalPersistence2D:typed` | tcripser.T | 67.95 / 74.26 | 60.61 / 62.89 | 128.7 / 126.1 | 1.73 -> 2.00 | ok / ok |
| cubical_T2d.S | `computeCubicalPersistence2D` | gudhi.cubical.T | 0.21 / 0.23 | 0.19 / 0.20 | 3.46 / 3.67 | 14.96 -> 17.97 | ok / ok |
| cubical_T2d.S | `computeCubicalPersistence2D` | tcripser.T | 0.21 / 0.23 | 0.19 / 0.20 | 1.19 / 1.01 | 5.13 -> 4.93 | ok / ok |
| cubical_T2d.S | `computeCubicalPersistence2D:typed` | gudhi.cubical.T | 0.22 / 0.23 | 0.19 / 0.21 | 3.46 / 3.67 | 14.84 -> 17.42 | ok / ok |
| cubical_T2d.S | `computeCubicalPersistence2D:typed` | tcripser.T | 0.22 / 0.23 | 0.19 / 0.21 | 1.19 / 1.01 | 5.09 -> 4.78 | ok / ok |
| cubical_T3d.L | `computeCubicalPersistence` | gudhi.cubical.T | 846.5 / 889.4 | 657.0 / 803.6 | 7,899 / 7,890 | 8.88 -> 9.82 | ok / ok |
| cubical_T3d.L | `computeCubicalPersistence` | tcripser.T | 846.5 / 889.4 | 657.0 / 803.6 | 1,725 / 1,726 | 1.94 -> 2.15 | ok / ok |
| cubical_T3d.L | `computeCubicalPersistence:typed` | gudhi.cubical.T | 841.1 / 895.9 | 674.9 / 738.3 | 7,899 / 7,890 | 8.82 -> 10.69 | ok / ok |
| cubical_T3d.L | `computeCubicalPersistence:typed` | tcripser.T | 841.1 / 895.9 | 674.9 / 738.3 | 1,725 / 1,726 | 1.93 -> 2.34 | ok / ok |
| cubical_T3d.S | `computeCubicalPersistence` | gudhi.cubical.T | 0.58 / 0.60 | 0.51 / 0.56 | 7.44 / 7.60 | 12.43 -> 13.46 | ok / ok |
| cubical_T3d.S | `computeCubicalPersistence` | tcripser.T | 0.58 / 0.60 | 0.51 / 0.56 | 1.69 / 1.69 | 2.82 -> 3.00 | ok / ok |
| cubical_T3d.S | `computeCubicalPersistence:typed` | gudhi.cubical.T | 0.56 / 0.59 | 0.53 / 0.56 | 7.44 / 7.60 | 12.58 -> 13.51 | ok / ok |
| cubical_T3d.S | `computeCubicalPersistence:typed` | tcripser.T | 0.56 / 0.59 | 0.53 / 0.56 | 1.69 / 1.69 | 2.86 -> 3.01 | ok / ok |
| cubical_V2d.L | `computeCubicalPersistenceFromVertices2D` | cripser.V | 71.32 / 73.47 | 59.82 / 64.38 | 134.9 / 125.1 | 1.84 -> 1.94 | ok / ok |
| cubical_V2d.L | `computeCubicalPersistenceFromVertices2D` | gudhi.cubical.V | 71.32 / 73.47 | 59.82 / 64.38 | 909.4 / 893.2 | 12.38 -> 13.87 | ok / ok |
| cubical_V2d.L | `computeCubicalPersistenceFromVertices2D:typed` | cripser.V | 70.71 / 74.19 | 61.01 / 63.63 | 134.9 / 125.1 | 1.82 -> 1.97 | ok / ok |
| cubical_V2d.L | `computeCubicalPersistenceFromVertices2D:typed` | gudhi.cubical.V | 70.71 / 74.19 | 61.01 / 63.63 | 909.4 / 893.2 | 12.26 -> 14.04 | ok / ok |
| cubical_V2d.S | `computeCubicalPersistenceFromVertices2D` | cripser.V | 0.20 / 0.22 | 0.19 / 0.20 | 1.43 / 1.16 | 6.41 -> 5.85 | ok / ok |
| cubical_V2d.S | `computeCubicalPersistenceFromVertices2D` | gudhi.cubical.V | 0.20 / 0.22 | 0.19 / 0.20 | 2.18 / 2.42 | 9.77 -> 12.16 | ok / ok |
| cubical_V2d.S | `computeCubicalPersistenceFromVertices2D:typed` | cripser.V | 0.21 / 0.24 | 0.18 / 0.21 | 1.43 / 1.16 | 6.03 -> 5.62 | ok / ok |
| cubical_V2d.S | `computeCubicalPersistenceFromVertices2D:typed` | gudhi.cubical.V | 0.21 / 0.24 | 0.18 / 0.21 | 2.18 / 2.42 | 9.19 -> 11.68 | ok / ok |
| cubical_cells_2d.L | `computeCubicalComplex2D` | gudhi.cubical.cells | 1,114 / 1,150 | 21.01 / 22.40 | 70.77 / 67.15 | 0.06 -> 3.00 | ok / ok |
| cubical_cells_2d.L | `computeCubicalComplex2D:typed` | gudhi.cubical.cells | 1,120 / 1,140 | 21.33 / 21.61 | 70.77 / 67.15 | 0.06 -> 3.11 | ok / ok |
| cubical_cells_2d.S | `computeCubicalComplex2D` | gudhi.cubical.cells | 15.30 / 16.00 | 0.35 / 0.39 | 1.74 / 1.73 | 0.11 -> 4.43 | ok / ok |
| cubical_cells_2d.S | `computeCubicalComplex2D:typed` | gudhi.cubical.cells | 15.11 / 15.73 | 0.35 / 0.38 | 1.74 / 1.73 | 0.11 -> 4.51 | ok / ok |
| cubical_cells_3d.L | `computeCubicalComplex` | gudhi.cubical.cells | 2,359 / 2,417 | 35.66 / 36.80 | 103.4 / 108.0 | 0.04 -> 2.93 | ok / ok |
| cubical_cells_3d.L | `computeCubicalComplex3D` | gudhi.cubical.cells | 2,352 / 2,436 | 35.83 / 36.78 | 103.4 / 108.0 | 0.04 -> 2.93 | ok / ok |
| cubical_cells_3d.L | `computeCubicalComplex3D:typed` | gudhi.cubical.cells | 2,401 / 2,466 | 35.85 / 37.80 | 103.4 / 108.0 | 0.04 -> 2.86 | ok / ok |
| cubical_cells_3d.L | `computeCubicalComplex:typed` | gudhi.cubical.cells | 2,376 / 2,411 | 36.15 / 37.94 | 103.4 / 108.0 | 0.04 -> 2.85 | ok / ok |
| cubical_cells_3d.S | `computeCubicalComplex` | gudhi.cubical.cells | 33.57 / 35.05 | 0.55 / 0.59 | 2.14 / 2.19 | 0.06 -> 3.74 | ok / ok |
| cubical_cells_3d.S | `computeCubicalComplex3D` | gudhi.cubical.cells | 33.01 / 34.71 | 0.58 / 0.60 | 2.14 / 2.19 | 0.06 -> 3.67 | ok / ok |
| cubical_cells_3d.S | `computeCubicalComplex3D:typed` | gudhi.cubical.cells | 33.40 / 34.54 | 0.57 / 0.59 | 2.14 / 2.19 | 0.06 -> 3.68 | ok / ok |
| cubical_cells_3d.S | `computeCubicalComplex:typed` | gudhi.cubical.cells | 34.04 / 34.72 | 0.57 / 0.60 | 2.14 / 2.19 | 0.06 -> 3.64 | ok / ok |
| kfold.L | `buildKFoldCoverComplexHandle` | rhomboid.fslices | 1,335 / 1,352 | 1,301 / 1,319 | 8,054 / 7,875 | 5.96 -> 5.97 | DIS / DIS |
| kfold.L | `computeKFoldCoverComplex` | rhomboid.fslices | 1,983 / 2,018 | 1,383 / 1,394 | 8,054 / 7,875 | 3.99 -> 5.65 | DIS / DIS |
| kfold.L | `computeKFoldCoverComplexFlat` | rhomboid.fslices | 1,448 / 1,458 | - | 8,054 / - | 5.52 -> - | DIS / - |
| kfold.L | `computeKFoldCoverPipeline` | rhomboid.fslices | 1,603 / 1,632 | 1,549 / 1,582 | 8,054 / 7,875 | 4.93 -> 4.98 | ok / ok |
| kfold.S | `buildKFoldCoverComplexHandle` | rhomboid.fslices | 93.05 / 94.32 | 91.38 / 92.57 | 554.1 / 557.2 | 5.87 -> 6.02 | DIS / DIS |
| kfold.S | `computeKFoldCoverComplex` | rhomboid.fslices | 141.8 / 146.8 | 96.13 / 97.69 | 554.1 / 557.2 | 3.78 -> 5.70 | DIS / DIS |
| kfold.S | `computeKFoldCoverComplexFlat` | rhomboid.fslices | 98.59 / 99.24 | - | 554.1 / - | 5.58 -> - | DIS / - |
| kfold.S | `computeKFoldCoverPipeline` | rhomboid.fslices | 107.7 / 109.0 | 106.6 / 108.3 | 554.1 / 557.2 | 5.08 -> 5.14 | ok / ok |
| persistence.L | `computeBettiCurve` | gudhi.st.betticurve | 6,224 / 6,227 | 435.3 / 455.5 | 5,889 / 5,318 | 0.95 -> 11.67 | ok / ok |
| persistence.L | `computeBettiNumbers` | gudhi.st.betti | 3,199 / 3,433 | 371.2 / 391.0 | 1,249 / 1,195 | 0.36 -> 3.06 | ok / ok |
| persistence.L | `computePersistence` | gudhi.st.persistence | 4,660 / 5,054 | 423.5 / 453.9 | 3,173 / 3,114 | 0.63 -> 6.86 | ok / ok |
| persistence.L | `computePersistenceFlat` | gudhi.st.persistence | 2,697 / 2,822 | - | 3,173 / - | 1.12 -> - | ok / - |
| persistence.S | `computeBettiCurve` | gudhi.st.betticurve | 97.73 / 99.63 | 9.99 / 10.24 | 103.3 / 95.05 | 1.04 -> 9.29 | ok / ok |
| persistence.S | `computeBettiNumbers` | gudhi.st.betti | 73.29 / 77.44 | 8.36 / 8.83 | 20.83 / 18.92 | 0.27 -> 2.14 | ok / ok |
| persistence.S | `computePersistence` | gudhi.st.persistence | 103.1 / 104.9 | 10.16 / 10.26 | 50.73 / 45.50 | 0.48 -> 4.43 | ok / ok |
| persistence.S | `computePersistenceFlat` | gudhi.st.persistence | 41.12 / 42.18 | - | 50.73 / - | 1.20 -> - | ok / - |
| rips_thr.L | `computeRipsPersistence` | gudhi.rips.persistence | 11.29 / 15.96 | 9.86 / 10.52 | 2,834 / 2,044 | 177.54 -> 194.36 | ok / ok |
| rips_thr.L | `computeRipsPersistence` | gudhi.ripspers.points | 11.29 / 15.96 | 9.86 / 10.52 | 32.81 / 31.61 | 2.06 -> 3.01 | ok / ok |
| rips_thr.L | `computeRipsPersistence` | ripser.points | 11.29 / 15.96 | 9.86 / 10.52 | 321.0 / 228.2 | 20.11 -> 21.70 | ok / ok |
| rips_thr.L | `computeRipsPersistence:typed` | gudhi.rips.persistence | 11.49 / 23.70 | 10.00 / 10.70 | 2,834 / 2,044 | 119.60 -> 191.08 | ok / ok |
| rips_thr.L | `computeRipsPersistence:typed` | gudhi.ripspers.points | 11.49 / 23.70 | 10.00 / 10.70 | 32.81 / 31.61 | 1.38 -> 2.95 | ok / ok |
| rips_thr.L | `computeRipsPersistence:typed` | ripser.points | 11.49 / 23.70 | 10.00 / 10.70 | 321.0 / 228.2 | 13.55 -> 21.33 | ok / ok |
| rips_thr.S | `computeRipsPersistence` | gudhi.rips.persistence | 0.55 / 0.57 | 0.53 / 0.55 | 34.39 / 31.65 | 60.18 -> 57.23 | ok / ok |
| rips_thr.S | `computeRipsPersistence` | gudhi.ripspers.points | 0.55 / 0.57 | 0.53 / 0.55 | 2.48 / 1.99 | 4.34 -> 3.60 | ok / ok |
| rips_thr.S | `computeRipsPersistence` | ripser.points | 0.55 / 0.57 | 0.53 / 0.55 | 6.50 / 6.33 | 11.37 -> 11.44 | ok / ok |
| rips_thr.S | `computeRipsPersistence:typed` | gudhi.rips.persistence | 0.56 / 0.58 | 0.54 / 0.54 | 34.39 / 31.65 | 59.44 -> 58.35 | ok / ok |
| rips_thr.S | `computeRipsPersistence:typed` | gudhi.ripspers.points | 0.56 / 0.58 | 0.54 / 0.54 | 2.48 / 1.99 | 4.28 -> 3.67 | ok / ok |
| rips_thr.S | `computeRipsPersistence:typed` | ripser.points | 0.56 / 0.58 | 0.54 / 0.54 | 6.50 / 6.33 | 11.23 -> 11.67 | ok / ok |
| rips_tree.L | `buildRipsComplexHandle` | gudhi.rips.tree | 79.87 / 83.84 | 54.76 / 56.92 | 80.41 / 74.40 | 0.96 -> 1.31 | ok / ok |
| rips_tree.L | `computeRipsComplex` | gudhi.rips.filtration | 2,812 / 3,677 | 79.56 / 88.41 | 1,218 / 961.4 | 0.33 -> 10.87 | ok / ok |
| rips_tree.L | `computeRipsComplex:typed` | gudhi.rips.filtration | 2,769 / 3,578 | 80.82 / 87.52 | 1,218 / 961.4 | 0.34 -> 10.98 | ok / ok |
| rips_tree.L | `computeRipsComplexFlat` | gudhi.rips.filtration | 652.8 / 732.3 | - | 1,218 / - | 1.66 -> - | ok / - |
| rips_tree.L | `computeRipsPipeline` | gudhi.rips.persistence | 1,870 / 2,010 | 298.9 / 311.6 | 2,684 / 1,987 | 1.34 -> 6.38 | ok / ok |
| rips_tree.L | `computeRipsPipeline:withSimplices` | gudhi.rips.filtration+persistence | 2,201 / 2,316 | 310.4 / 349.1 | 3,094 / 2,583 | 1.34 -> 7.40 | ok / ok |
| rips_tree.S | `buildRipsComplexHandle` | gudhi.rips.tree | 2.19 / 2.25 | 1.78 / 1.82 | 2.17 / 2.17 | 0.96 -> 1.19 | ok / ok |
| rips_tree.S | `computeRipsComplex` | gudhi.rips.filtration | 68.37 / 70.54 | 2.27 / 2.32 | 16.73 / 17.15 | 0.24 -> 7.40 | ok / ok |
| rips_tree.S | `computeRipsComplex:typed` | gudhi.rips.filtration | 72.83 / 74.40 | 2.15 / 2.31 | 16.73 / 17.15 | 0.22 -> 7.42 | ok / ok |
| rips_tree.S | `computeRipsComplexFlat` | gudhi.rips.filtration | 9.84 / 10.35 | - | 16.73 / - | 1.62 -> - | ok / - |
| rips_tree.S | `computeRipsPipeline` | gudhi.rips.persistence | 28.55 / 29.65 | 7.41 / 7.51 | 31.84 / 32.63 | 1.07 -> 4.35 | ok / ok |
| rips_tree.S | `computeRipsPipeline:withSimplices` | gudhi.rips.filtration+persistence | 30.72 / 33.56 | 7.47 / 7.79 | 40.48 / 43.28 | 1.21 -> 5.55 | ok / ok |
| rips_tree_dm.L | `computeRipsComplexFromDistanceMatrix` | gudhi.rips_dm.filtration | 3,203 / 3,483 | 95.97 / 98.98 | 1,234 / 992.8 | 0.35 -> 10.03 | ok / ok |
| rips_tree_dm.L | `computeRipsComplexFromDistanceMatrix:typed` | gudhi.rips_dm.filtration | 3,313 / 3,461 | 95.15 / 100.1 | 1,234 / 992.8 | 0.36 -> 9.92 | ok / ok |
| rips_tree_dm.S | `computeRipsComplexFromDistanceMatrix` | gudhi.rips_dm.filtration | 70.22 / 72.87 | 2.14 / 2.24 | 15.76 / 16.65 | 0.22 -> 7.44 | ok / ok |
| rips_tree_dm.S | `computeRipsComplexFromDistanceMatrix:typed` | gudhi.rips_dm.filtration | 70.38 / 73.56 | 2.20 / 2.28 | 15.76 / 16.65 | 0.21 -> 7.29 | ok / ok |
| ripser.L | `computeRipsPersistence` | gudhi.ripspers.points | 341.9 / 387.0 | 297.6 / 304.9 | 934.7 / 747.2 | 2.42 -> 2.45 | ok / ok |
| ripser.L | `computeRipsPersistence` | ripser.points | 341.9 / 387.0 | 297.6 / 304.9 | 1,060 / 858.0 | 2.74 -> 2.81 | ok / ok |
| ripser.L | `computeRipsPersistence:typed` | gudhi.ripspers.points | 345.7 / 374.0 | 283.7 / 297.6 | 934.7 / 747.2 | 2.50 -> 2.51 | ok / ok |
| ripser.L | `computeRipsPersistence:typed` | ripser.points | 345.7 / 374.0 | 283.7 / 297.6 | 1,060 / 858.0 | 2.84 -> 2.88 | ok / ok |
| ripser.L | `computeRipsPersistenceRipserWithRepresentatives` | ripser.points.cocycles | 1,451 / 1,763 | 1,085 / 1,141 | 1,072 / 864.5 | 0.61 -> 0.76 | ok / ok |
| ripser.S | `computeRipsPersistence` | gudhi.ripspers.points | 1.91 / 1.99 | 1.93 / 2.00 | 9.43 / 9.73 | 4.74 -> 4.87 | ok / ok |
| ripser.S | `computeRipsPersistence` | ripser.points | 1.91 / 1.99 | 1.93 / 2.00 | 13.44 / 12.49 | 6.77 -> 6.25 | ok / ok |
| ripser.S | `computeRipsPersistence:typed` | gudhi.ripspers.points | 1.91 / 2.00 | 1.85 / 1.95 | 9.43 / 9.73 | 4.71 -> 4.99 | ok / ok |
| ripser.S | `computeRipsPersistence:typed` | ripser.points | 1.91 / 2.00 | 1.85 / 1.95 | 13.44 / 12.49 | 6.71 -> 6.40 | ok / ok |
| ripser.S | `computeRipsPersistenceRipserWithRepresentatives` | ripser.points.cocycles | 17.23 / 19.03 | 16.72 / 17.60 | 12.94 / 13.29 | 0.68 -> 0.75 | ok / ok |
| ripser_dm.L | `computeRipsPersistenceFromDistanceMatrix` | gudhi.ripspers.dm | 320.2 / 379.2 | 303.8 / 316.7 | 893.8 / 766.2 | 2.36 -> 2.42 | ok / ok |
| ripser_dm.L | `computeRipsPersistenceFromDistanceMatrix` | ripser.dm | 320.2 / 379.2 | 303.8 / 316.7 | 1,147 / 877.6 | 3.03 -> 2.77 | ok / ok |
| ripser_dm.L | `computeRipsPersistenceFromDistanceMatrix:typed` | gudhi.ripspers.dm | 309.1 / 361.2 | 301.3 / 313.6 | 893.8 / 766.2 | 2.47 -> 2.44 | ok / ok |
| ripser_dm.L | `computeRipsPersistenceFromDistanceMatrix:typed` | ripser.dm | 309.1 / 361.2 | 301.3 / 313.6 | 1,147 / 877.6 | 3.18 -> 2.80 | ok / ok |
| ripser_dm.L | `computeRipsPersistenceRipserWithRepresentativesFromDistanceMatrix` | ripser.dm.cocycles | 1,366 / 1,612 | 1,116 / 1,231 | 1,196 / 891.7 | 0.74 -> 0.72 | ok / ok |
| ripser_dm.S | `computeRipsPersistenceFromDistanceMatrix` | gudhi.ripspers.dm | 2.00 / 2.15 | 1.95 / 2.02 | 9.52 / 9.37 | 4.42 -> 4.64 | ok / ok |
| ripser_dm.S | `computeRipsPersistenceFromDistanceMatrix` | ripser.dm | 2.00 / 2.15 | 1.95 / 2.02 | 11.93 / 12.54 | 5.54 -> 6.22 | ok / ok |
| ripser_dm.S | `computeRipsPersistenceFromDistanceMatrix:typed` | gudhi.ripspers.dm | 2.07 / 2.97 | 1.97 / 2.02 | 9.52 / 9.37 | 3.20 -> 4.64 | ok / ok |
| ripser_dm.S | `computeRipsPersistenceFromDistanceMatrix:typed` | ripser.dm | 2.07 / 2.97 | 1.97 / 2.02 | 11.93 / 12.54 | 4.01 -> 6.21 | ok / ok |
| ripser_dm.S | `computeRipsPersistenceRipserWithRepresentativesFromDistanceMatrix` | ripser.dm.cocycles | 20.46 / 26.06 | 18.91 / 20.20 | 13.27 / 12.46 | 0.51 -> 0.62 | ok / ok |
| voc.L | `computeVolumeOptimalCycle` | homcloud.lp.one | 726.3 / 789.7 | 516.9 / 599.7 | 1,344 / 1,237 | 1.70 -> 2.06 | ok / ok |
| voc.L | `computeVolumeOptimalCycle` | homcloud.phtrees.one | 726.3 / 789.7 | 516.9 / 599.7 | 1,017 / 968.5 | 1.29 -> 1.61 | ok / ok |
| voc.L | `computeVolumeOptimalCyclesMergeTree` | homcloud.phtrees.all | 815.8 / 894.5 | 633.3 / 681.6 | 1,265 / 1,161 | 1.41 -> 1.70 | ok / ok |
| voc.S | `computeVolumeOptimalCycle` | homcloud.lp.one | 21.58 / 22.44 | 15.31 / 15.78 | 122.6 / 124.0 | 5.47 -> 7.86 | ok / ok |
| voc.S | `computeVolumeOptimalCycle` | homcloud.phtrees.one | 21.58 / 22.44 | 15.31 / 15.78 | 19.72 / 18.54 | 0.88 -> 1.17 | ok / ok |
| voc.S | `computeVolumeOptimalCyclesMergeTree` | homcloud.phtrees.all | 24.54 / 27.16 | 17.01 / 17.92 | 20.70 / 19.89 | 0.76 -> 1.11 | ok / ok |

## Reproduce

```sh
git -C <tda-wasm> worktree add <wt> bench/python-comparison      # db3889f9
cd <wt>/benchmarks/python_comparison
git -C <wt> apply <this branch>/benchmarks/flat_api/python_comparison.patch
python gen_inputs.py                                             # as on that branch
ONLY='^(rips_tree|rips_tree_dm|rips_thr|ripser|ripser_dm|alpha|persistence|cubical_cells_2d|cubical_cells_3d|cubical_T2d|cubical_V2d|cubical_T3d|kfold|voc)\.'
python run_bench.py --dist <3580c3c8 dist> --label before-3580c3c8 --only "$ONLY"
python run_bench.py --dist <this branch dist> --label after-flat-api --only "$ONLY"
python <this branch>/benchmarks/flat_api/compare.py results/before-3580c3c8.json results/after-flat-api.json --json results.json
python <this branch>/benchmarks/flat_api/headline.py results.json
```
