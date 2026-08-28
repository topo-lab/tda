# tda-wasm vs native packages — comparative benchmark

- Environment: macOS-26.5.2-arm64-arm-64bit-Mach-O, 24 CPUs (all three packages ran here, back to back, in one session — identical hardware, kernel and libc)
- Date: 2026-08-28T08:20:19.969Z
- tda-wasm: Node v24.4.0
- tda-wasm build: emsdk 4.0.15, BUILD_MODE=release, c++20; GUDHI headers from /usr/local/include; src/geom over third_party/geogram_delaunay (no CGAL)
- Native: gudhi 3.12.0 (native Python), Python 3.13.4, numpy 2.1.3
- ripser.py 0.6.15
- Methodology: 2 warmup iterations, median of 5 measured runs, wall clock, single process. Datasets are bit-identical across packages (shared LCG, seed 42).
- Ratio column: tda-wasm time / other time (< 1.00x means tda-wasm is faster).

## Rips persistence end-to-end (point cloud -> diagram)

Threshold 2.0 over unit-square 2D points (complete graph; worst-case simplex growth). tda-wasm and GUDHI build the full 2-skeleton simplex tree; ripser (maxdim=1, same H0/H1 output) works from implicit cofacets and never materializes the complex.

| Points | tda-wasm (ms) | GUDHI native (ms) | vs GUDHI | ripser.py (ms) | vs ripser |
|---:|---:|---:|---:|---:|---:|
| 10 | 0.44 | 0.03 | 13.53x | 0.11 | 3.94x |
| 50 | 53.61 | 5.28 | 10.15x | 0.37 | 143.09x |
| 100 | 439.72 | 56.40 | 7.80x | 1.40 | 314.20x |
| 200 | 3,934.31 | 559.81 | 7.03x | 6.96 | 565.60x |

ripser.py at maxdim=2 (computes H2 from tetrahedra — more work than the 2-skeleton runs above): 10 pts: 0.11 ms, 50 pts: 4.03 ms, 100 pts: 34.91 ms, 200 pts: 320.52 ms.

## tda-wasm vs native GUDHI, per operation

### Rips complex construction

| Size | tda-wasm (ms) | GUDHI native (ms) | Ratio |
|---:|---:|---:|---:|
| 10 points | 0.36 | 0.01 | 36.75x |
| 50 points | 22.29 | 0.29 | 75.97x |
| 100 points | 164.76 | 1.67 | 98.44x |
| 200 points | 1,356.03 | 12.99 | 104.40x |

### Alpha complex construction (3D)

| Size | tda-wasm (ms) | GUDHI native (ms) | Ratio |
|---:|---:|---:|---:|
| 10 points | 0.20 | 0.06 | 3.28x |
| 50 points | 1.85 | 0.90 | 2.05x |
| 100 points | 3.91 | 2.27 | 1.72x |
| 200 points | 8.31 | 5.21 | 1.59x |
| 500 points | 22.85 | 14.29 | 1.60x |

### Cubical complex + persistence (2D image)

| Size | tda-wasm (ms) | GUDHI native (ms) | Ratio |
|---:|---:|---:|---:|
| 10x10 | 0.40 | 0.06 | 6.83x |
| 20x20 | 1.43 | 0.26 | 5.43x |
| 50x50 | 8.27 | 2.01 | 4.11x |
| 100x100 | 35.30 | 8.66 | 4.07x |

### Persistence on pre-built complex

| Size | tda-wasm (ms) | GUDHI native (ms) | Ratio |
|---:|---:|---:|---:|
| 10 points | 0.42 | 0.03 | 16.24x |
| 50 points | 33.60 | 7.27 | 4.62x |
| 100 points | 267.03 | 73.45 | 3.64x |
| 200 points | 2,448.87 | 733.23 | 3.34x |

### Bottleneck distance (exact)

| Size | tda-wasm (ms) | GUDHI native (ms) | Ratio |
|---:|---:|---:|---:|
| 10 pairs | 0.04 | 0.14 | 0.30x |
| 50 pairs | 0.45 | 0.58 | 0.77x |
| 100 pairs | 1.60 | 1.16 | 1.38x |
| 200 pairs | 7.23 | 2.89 | 2.50x |
| 500 pairs | 49.33 | 7.21 | 6.84x |

### Betti curve (5 filtration values)

| Size | tda-wasm (ms) | GUDHI native (ms) | Ratio |
|---:|---:|---:|---:|
| 10 points | 0.23 | 0.02 | 12.38x |
| 50 points | 28.57 | 4.29 | 6.66x |
| 100 points | 242.08 | 49.24 | 4.92x |
| 200 points | 2,303.38 | 498.27 | 4.62x |

### Persistence landscape (level 1, 100 pts)

| Size | tda-wasm (ms) | GUDHI native (ms) | Ratio |
|---:|---:|---:|---:|
| 10 pairs | 0.04 | 0.03 | 1.59x |
| 50 pairs | 0.07 | 0.05 | 1.31x |
| 100 pairs | 0.12 | 0.08 | 1.47x |
| 200 pairs | 0.21 | 0.14 | 1.55x |
| 500 pairs | 0.37 | 0.30 | 1.22x |

### Persistence image (20x20)

| Size | tda-wasm (ms) | GUDHI native (ms) | Ratio |
|---:|---:|---:|---:|
| 10 pairs | 0.06 | 0.19 | 0.29x |
| 50 pairs | 0.11 | 0.42 | 0.26x |
| 100 pairs | 0.20 | 0.48 | 0.43x |
| 200 pairs | 0.35 | 0.69 | 0.51x |
| 500 pairs | 0.80 | 1.76 | 0.45x |

## Recorded but NOT comparable

- **Wasserstein distance**: tda-wasm uses Hera's auction-based optimal transport at its default 0.01 relative-error tolerance; GUDHI uses POT exact optimal transport. Both approximate the same quantity, but one is an epsilon-approximation and the other is exact, so the timings are not a like-for-like comparison.
  - GUDHI exact OT (pairs: ms) — 10: 0.12 ms, 50: 0.19 ms, 100: 0.42 ms, 200: 1.58 ms, 500: 9.62 ms
  - tda-wasm Hera OT (pairs: ms) — 10: 0.32 ms, 50: 2.82 ms, 100: 9.08 ms, 200: 31.64 ms, 500: 108.11 ms

## Caveats

- tda-wasm timings include JS<->WASM input/output conversion on every call; native timings operate on pre-built numpy arrays. The "persistence" and "betti curve" sections additionally rebuild the simplex tree inside the timer on the wasm side only. Both asymmetries favor native GUDHI.
- Landscape/image implementations differ in grid/weighting details (GUDHI representations vs tda-wasm); same parameters, but treat these rows as order-of-magnitude comparisons.
- Single-threaded throughout. tda-wasm builds alpha complexes in src/geom over the Geogram Delaunay PSM: exact predicates for the triangulation combinatorics, double-precision filtration values (no CGAL); GUDHI Python alpha complexes default to exact predicates.
