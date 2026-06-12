# Benchmark Results (wasm-only, host hardware)

> **Superseded for comparisons:** see [`RESULTS_COMPARISON.md`](RESULTS_COMPARISON.md)
> for tda-wasm vs native GUDHI vs ripser.py, all run in one container on
> identical hardware with bit-identical datasets. Also note the persistence,
> Betti-curve, and end-to-end rows below predate the `persistence_dim_max`
> fix (issues #2/#3) and undercount pairs on these complete-skeleton
> datasets; the comparison report reflects the fixed library.

- Date: 2026-06-11
- Machine: Apple M2 Ultra, 128 GB RAM (macOS, Darwin 25.3.0)
- Node: v24.4.0
- Toolchain: emsdk 4.0.15, GUDHI 3.11 headers, CGAL 6.1
- Methodology: 2 warmup iterations, median of 5 measured runs, wall clock (`performance.now()`), single process
- Raw data: `benchmark_results_wasm.json`
- Native Python GUDHI comparison: **not run** — `python3 -c "import gudhi"` fails on this machine (module not installed)

## 1. Rips complex construction (2D points, maxEdgeLength=2.0, max dim 2)

| Points | Simplices | Median ms | Throughput (pts/s) |
|-------:|----------:|----------:|-------------------:|
| 10 | 175 | 0.69 | 14,450 |
| 50 | 20,875 | 30.23 | 1,654 |
| 100 | 166,750 | 228.14 | 438 |
| 200 | 1,333,500 | 1,877.41 | 107 |

Caveat: maxEdgeLength=2.0 over unit-square points yields the complete 2-skeleton, so simplex count grows as C(n,3); time is roughly linear in simplex count (~0.7M simplices/s). n=500 (~20.7M simplices) omitted.

## 2. Weighted alpha complex (3D points, weight=0)

| Points | Simplices | Median ms | Throughput (pts/s) |
|-------:|----------:|----------:|-------------------:|
| 10 | 107 | 0.30 | 33,841 |
| 50 | 1,015 | 2.74 | 18,235 |
| 100 | 2,323 | 6.04 | 16,555 |
| 200 | 5,061 | 13.74 | 14,558 |
| 500 | 13,407 | 39.42 | 12,683 |

## 3. Cubical complex (2D image)

| Image | Cells | Median ms | Throughput (cells/s) |
|------:|------:|----------:|---------------------:|
| 10x10 | 100 | 0.66 | 151,200 |
| 20x20 | 400 | 2.51 | 159,180 |
| 50x50 | 2,500 | 14.66 | 170,535 |
| 100x100 | 10,000 | 62.41 | 160,230 |

Linear scaling; throughput flat at ~160k cells/s.

## 4. Persistent homology (Z/2Z; input from Rips above, construction excluded)

| Points | Simplices | Pairs | Median ms |
|-------:|----------:|------:|----------:|
| 10 | 175 | 10 | 0.40 |
| 50 | 20,875 | 55 | 36.27 |
| 100 | 166,750 | 118 | 300.49 |
| 200 | 1,333,500 | 242 | 2,492.42 |

~535k simplices/s at the largest size. Includes JS→WASM simplex conversion of the input complex on every call.

## 5. Bottleneck distance (exact)

| Pairs | Median ms |
|------:|----------:|
| 10 | 0.14 |
| 50 | 1.47 |
| 100 | 3.56 |
| 200 | 12.46 |
| 500 | 65.62 |

Roughly quadratic in diagram size, as expected for the matching algorithm.

## 6. Wasserstein distance (q=2, greedy approximation)

| Pairs | Median ms |
|------:|----------:|
| 10 | 0.01 |
| 50 | 0.04 |
| 100 | 0.10 |
| 200 | 0.15 |
| 500 | 0.39 |

Caveat: greedy matching, not exact optimal transport; not comparable to Python GUDHI's Wasserstein.

## 7. Betti curve (5 filtration values; input complex construction excluded)

| Points | Median ms |
|-------:|----------:|
| 10 | 0.29 |
| 50 | 35.74 |
| 100 | 297.28 |
| 200 | 2,588.55 |

Cost mirrors persistence computation (dominated by it internally).

## 8. Persistence landscape (level 1, 100 evaluation points)

| Pairs | Median ms |
|------:|----------:|
| 10 | 0.07 |
| 50 | 0.08 |
| 100 | 0.12 |
| 200 | 0.21 |
| 500 | 0.39 |

## 9. Persistence image (20x20, sigma 0.1)

| Pairs | Median ms |
|------:|----------:|
| 10 | 0.08 |
| 50 | 0.15 |
| 100 | 0.21 |
| 200 | 0.41 |
| 500 | 0.81 |

## Notes

- A WASM heap leak in the wrapper's simplex result conversion (undeleted embind
  `SimplexData` and `vertices` handles, ~50 MB leaked per Rips call at n=100)
  was found while running this suite with repeated iterations and fixed in
  `src/persistent_cohomology.ts` (`convertVectorSimplexData`). Before the fix,
  the n=200 sections aborted at the 2 GB WASM memory limit. The fix also cut
  Rips result conversion time by ~2.5x (n=100: 560 ms → 228 ms median).
- Single-threaded; inexact `Epick_d` CGAL kernel.
