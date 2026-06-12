# tda-wasm vs native packages — comparative benchmark

- Container: Linux-6.12.54-linuxkit-aarch64-with-glibc2.36, 24 CPUs (all packages ran in this same container — identical hardware, kernel, and libc)
- tda-wasm: Node v24.16.0
- Native: gudhi 3.12.0 (native Python), Python 3.12.13, numpy 2.4.6
- ripser.py 0.6.15
- Methodology: 2 warmup iterations, median of 5 measured runs, wall clock, single process. Datasets are bit-identical across packages (shared LCG, seed 42).
- Ratio column: tda-wasm time / other time (< 1.00x means tda-wasm is faster).

## Rips persistence end-to-end (point cloud -> diagram)

Threshold 2.0 over unit-square 2D points (complete graph; worst-case simplex growth). tda-wasm and GUDHI build the full 2-skeleton simplex tree; ripser (maxdim=1, same H0/H1 output) works from implicit cofacets and never materializes the complex.

| Points | tda-wasm (ms) | GUDHI native (ms) | vs GUDHI | ripser.py (ms) | vs ripser |
|---:|---:|---:|---:|---:|---:|
| 10 | 0.54 | 0.04 | 14.04x | 0.14 | 3.71x |
| 50 | 65.90 | 5.30 | 12.44x | 0.60 | 110.66x |
| 100 | 531.11 | 50.50 | 10.52x | 2.29 | 232.36x |
| 200 | 4,875.50 | 535.64 | 9.10x | 11.87 | 410.68x |

ripser.py at maxdim=2 (computes H2 from tetrahedra — more work than the 2-skeleton runs above): 10 pts: 0.15 ms, 50 pts: 7.06 ms, 100 pts: 62.40 ms, 200 pts: 575.91 ms.

## tda-wasm vs native GUDHI, per operation

### Rips complex construction

| Size | tda-wasm (ms) | GUDHI native (ms) | Ratio |
|---:|---:|---:|---:|
| 10 points | 0.48 | 0.01 | 48.13x |
| 50 points | 29.81 | 0.33 | 90.07x |
| 100 points | 202.06 | 1.38 | 146.59x |
| 200 points | 1,666.57 | 11.06 | 150.68x |

### Alpha complex construction (3D)

| Size | tda-wasm (ms) | GUDHI native (ms) | Ratio |
|---:|---:|---:|---:|
| 10 points | 0.28 | 0.07 | 3.86x |
| 50 points | 2.53 | 1.00 | 2.52x |
| 100 points | 5.62 | 2.74 | 2.06x |
| 200 points | 12.43 | 5.96 | 2.09x |
| 500 points | 34.51 | 16.50 | 2.09x |

### Cubical complex + persistence (2D image)

| Size | tda-wasm (ms) | GUDHI native (ms) | Ratio |
|---:|---:|---:|---:|
| 10x10 | 0.49 | 0.05 | 9.13x |
| 20x20 | 1.76 | 0.38 | 4.65x |
| 50x50 | 10.63 | 1.82 | 5.85x |
| 100x100 | 46.31 | 6.76 | 6.85x |

### Persistence on pre-built complex

| Size | tda-wasm (ms) | GUDHI native (ms) | Ratio |
|---:|---:|---:|---:|
| 10 points | 0.52 | 0.03 | 20.57x |
| 50 points | 36.90 | 7.58 | 4.87x |
| 100 points | 320.41 | 81.32 | 3.94x |
| 200 points | 2,962.08 | 914.40 | 3.24x |

### Bottleneck distance (exact)

| Size | tda-wasm (ms) | GUDHI native (ms) | Ratio |
|---:|---:|---:|---:|
| 10 pairs | 0.09 | 0.12 | 0.79x |
| 50 pairs | 0.93 | 0.62 | 1.50x |
| 100 pairs | 3.12 | 1.09 | 2.87x |
| 200 pairs | 12.21 | 3.07 | 3.98x |
| 500 pairs | 74.78 | 8.84 | 8.46x |

### Betti curve (5 filtration values)

| Size | tda-wasm (ms) | GUDHI native (ms) | Ratio |
|---:|---:|---:|---:|
| 10 points | 0.28 | 0.02 | 15.94x |
| 50 points | 33.38 | 4.42 | 7.55x |
| 100 points | 294.21 | 43.95 | 6.69x |
| 200 points | 2,887.23 | 568.67 | 5.08x |

### Persistence landscape (level 1, 100 pts)

| Size | tda-wasm (ms) | GUDHI native (ms) | Ratio |
|---:|---:|---:|---:|
| 10 pairs | 0.06 | 0.03 | 2.23x |
| 50 pairs | 0.08 | 0.03 | 2.63x |
| 100 pairs | 0.13 | 0.04 | 3.01x |
| 200 pairs | 0.23 | 0.07 | 3.56x |
| 500 pairs | 0.43 | 0.13 | 3.34x |

### Persistence image (20x20)

| Size | tda-wasm (ms) | GUDHI native (ms) | Ratio |
|---:|---:|---:|---:|
| 10 pairs | 0.07 | 0.32 | 0.21x |
| 50 pairs | 0.13 | 0.34 | 0.38x |
| 100 pairs | 0.24 | 0.45 | 0.53x |
| 200 pairs | 0.40 | 0.64 | 0.63x |
| 500 pairs | 0.93 | 1.34 | 0.69x |

## Recorded but NOT comparable

- **Wasserstein distance**: tda-wasm implements a greedy approximation; GUDHI uses exact optimal transport (POT). Different algorithms, different answers — timing comparison is meaningless.
  - GUDHI exact (pairs: ms) — 10: 0.13 ms, 50: 0.21 ms, 100: 0.40 ms, 200: 1.20 ms, 500: 8.38 ms
  - tda-wasm greedy (pairs: ms) — 10: 0.01 ms, 50: 0.04 ms, 100: 0.11 ms, 200: 0.32 ms, 500: 0.45 ms

## Caveats

- tda-wasm timings include JS<->WASM input/output conversion on every call; native timings operate on pre-built numpy arrays. The "persistence" and "betti curve" sections additionally rebuild the simplex tree inside the timer on the wasm side only. Both asymmetries favor native GUDHI.
- Landscape/image implementations differ in grid/weighting details (GUDHI representations vs tda-wasm); same parameters, but treat these rows as order-of-magnitude comparisons.
- Single-threaded throughout. tda-wasm uses the inexact Epick_d CGAL kernel; GUDHI Python alpha complexes default to exact predicates.
