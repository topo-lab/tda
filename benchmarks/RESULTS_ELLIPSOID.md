# Rips-type ellipsoid complex — benchmark results

- Date: 2026-08-31
- Machine: Apple M2 Ultra, 128 GB RAM (macOS 26.5.2, Darwin 25.5.0)
- Node: v24.4.0
- Toolchain: emsdk 4.0.15, GUDHI 3.11.0 headers, `BUILD_MODE=release` (`-O3`,
  SIMD, native WASM exceptions, assertions off), C++20
- Methodology: 2 warmup iterations, median of 5 measured runs, wall clock
  (`performance.now()`), single process — same as `benchmark_wasm.mjs`
- Script: `node benchmarks/benchmark_ellipsoid.mjs`
- Raw data: `benchmark_results_ellipsoid.json`

`us/pair` is `(edges_ms - fit_ms) / pairs`, i.e. the birth-radius phase with the
ellipsoid fitting subtracted out. Fitting is measured separately by calling
`computeEllipsoidGeometry` on the same input. Both papers and the reference
implementation identify the pair phase as the bottleneck, so that is the number
worth comparing.

## Results

| case | points | pairs | fit (ms) | edges (ms) | us/pair | edges kept | dim 2 (ms) | dim-2 simplices |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| circle 2D n=50 k=10 q=2 | 50 | 1225 | 0.12 | 2.93 | 2.290 | 1225 | 23.71 | 20875 |
| circle 2D n=100 k=10 q=2 | 100 | 4950 | 0.30 | 8.98 | 1.755 | 4950 | 172.53 | 166750 |
| circle 2D n=200 k=17 q=2 | 200 | 19900 | 0.59 | 35.23 | 1.741 | 19900 | 1366.17 | 1333500 |
| uniform 2D n=200 k=17 q=2 | 200 | 19900 | 0.59 | 33.78 | 1.668 | 19900 | 1421.62 | 1333500 |
| uniform 3D n=200 k=17 q=2 | 200 | 19900 | 0.76 | 42.45 | 2.095 | 19900 | 1439.74 | 1333500 |
| uniform 3D n=200 k=17 pca | 200 | 19900 | 0.81 | 41.76 | 2.058 | 19900 | 1429.68 | 1333500 |
| uniform 3D n=300 k=17 q=2 | 300 | 44850 | 1.35 | 89.92 | 1.975 | 44850 | 5014.20 | 4500250 |
| uniform 3D n=300 k=17 q=8 | 300 | 44850 | 1.16 | 95.24 | 2.098 | 44850 | 5141.56 | 4500250 |
| uniform 3D n=300 k=17 q=2 cap 0.5 | 300 | 44850 | 1.27 | 2.62 | 0.030 | 197 | 2.64 | 551 |
| circle 2D n=200 k=17 q=2 cap 0.3 | 200 | 19900 | 0.51 | 3.87 | 0.169 | 1726 | 10.81 | 8626 |

`k=17` and `q=2` are the settings the paper reports as best for classification
(arXiv:2408.11450 §8.2).

## Comparison baselines

Measured on this machine, on the same task (fit ellipsoids on a 50-point noisy
2D circle with k=10, q=2, then compute all 1225 pair birth radii). Script:
`/tmp/ellipsoid-scratch/bench_ref.py` in the working notes; both baselines are
external packages run out of tree, neither is vendored.

| implementation | us/pair | vs this package |
| --- | ---: | ---: |
| a-zeg/ellipsoids @ d19c40ce — the paper's reference (Python, scipy `eigh` + `minimize_scalar` inside a bisection on r) | 677 | 1x |
| t-uda/ellphi 0.1.2 (MIT) — independent solver, C++ backend called per pair from Python | 16.9 | 40x |
| **tda-wasm `computeEllipsoidRipsComplex` (this table, same case)** | **2.29** | **296x** |

Two separate effects are stacked in that 296x and they should not be conflated:

1. **Algorithmic.** The reference runs an outer bisection on r (11-20 steps to
   its 1e-3 tolerance) with a full generalized eigendecomposition and a Brent
   minimization inside each step — a few hundred O(d^3) factorizations per pair.
   Because the K-function factors as `K(s; r) = 1 - g(s)/r^2`, the r dependence
   is a scalar and the outer loop is redundant; one concave maximization of `g`
   gives r\* in closed form. That is 10-14 Cholesky solves per pair instead of
   a few hundred factorizations, and it is also why our accuracy is bounded by
   double-precision rounding rather than by 1e-3. ellphi reaches the same
   formulation, which is why it is only 40x behind rather than 300x.
2. **Constant factors.** C++/WASM with hand-rolled 2x2 and 3x3 kernels versus
   Python calling into scipy per pair. The ellphi row isolates this: same
   mathematics, still 7x slower than us, essentially all of it Python call
   overhead on ~17 us of work.

Accuracy is not being traded away for either: over the 2232 fixture edges in
`rust/tda-core/tests/fixtures/ellipsoid/reference_oracles.txt` (archive/cpp:test/native/ellipsoid_fixture.hpp until 2026-10-16) our births agree with ellphi to 1.4e-13
relative, and with the reference to within its own 1e-3 bisection tolerance.

## Reading the dim-2 column

With no `maxFiltration` the proximity graph is complete — every pair of
ellipsoids eventually touches — so flag expansion enumerates all C(n,3) triples
and dominates everything else. The 5.0 s at n=300 is GUDHI's `expansion()`
building 4.5M simplices, not the ellipsoid solver; the Rips builder behaves the
same way for the same reason (see the note on case 1 in `README.md`).

The last two rows are the realistic shape. A cutoff does two things: it keeps the
graph sparse, and it lets the pruning bound skip pairs before the solver runs at
all. At n=300 in 3D, `maxFiltration = 0.5` drops the pair phase from 89.9 ms to
1.35 ms and the dim-2 build from 5014 ms to 2.6 ms. The 0.030 us/pair figure in
that row is amortized over all 44850 candidate pairs, most of which are
discarded by the bound without a factorization; it is not the cost of a solve.

Pass a `maxFiltration` for anything but small clouds.

## Not measured

- Scaling past n=300. The pair phase is still O(n^2) scans even when the bound
  rejects most of them; the kd-tree range query that makes it output-sensitive is
  on a separate branch (`TODO(feat/geom-kdtree)` in
  `archive/cpp:test/native/ellipsoid_complex.hpp`), and this table predates it.
- Persistence on top of the complex. That is the shared
  `computePersistence` path already covered in `RESULTS.md`.
- Browser figures. Node only, as with the rest of the suite.
