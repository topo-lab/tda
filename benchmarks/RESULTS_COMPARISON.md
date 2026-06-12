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
| 10 | 0.83 | 0.03 | 25.68x | 0.16 | 5.27x |
| 50 | 92.76 | 5.06 | 18.32x | 0.61 | 153.15x |
| 100 | 741.04 | 49.27 | 15.04x | 2.41 | 307.07x |
| 200 | 6,647.28 | 551.90 | 12.04x | 11.78 | 564.46x |

ripser.py at maxdim=2 (computes H2 from tetrahedra — more work than the 2-skeleton runs above): 10 pts: 0.16 ms, 50 pts: 6.52 ms, 100 pts: 62.34 ms, 200 pts: 584.37 ms.

## tda-wasm vs native GUDHI, per operation

### Rips complex construction

| Size | tda-wasm (ms) | GUDHI native (ms) | Ratio |
|---:|---:|---:|---:|
| 10 points | 0.65 | 0.01 | 69.42x |
| 50 points | 37.31 | 0.26 | 146.14x |
| 100 points | 277.17 | 1.37 | 201.89x |
| 200 points | 2,353.56 | 13.22 | 178.03x |

### Alpha complex construction (3D)

| Size | tda-wasm (ms) | GUDHI native (ms) | Ratio |
|---:|---:|---:|---:|
| 10 points | 0.37 | 0.07 | 5.52x |
| 50 points | 3.40 | 1.03 | 3.30x |
| 100 points | 7.19 | 2.57 | 2.80x |
| 200 points | 16.56 | 5.91 | 2.80x |
| 500 points | 45.92 | 15.87 | 2.89x |

### Cubical complex + persistence (2D image)

| Size | tda-wasm (ms) | GUDHI native (ms) | Ratio |
|---:|---:|---:|---:|
| 10x10 | 0.89 | 0.06 | 15.06x |
| 20x20 | 2.93 | 0.28 | 10.36x |
| 50x50 | 17.99 | 1.70 | 10.61x |
| 100x100 | 74.30 | 6.75 | 11.00x |

### Persistence on pre-built complex

| Size | tda-wasm (ms) | GUDHI native (ms) | Ratio |
|---:|---:|---:|---:|
| 10 points | 0.57 | 0.03 | 22.13x |
| 50 points | 51.38 | 7.56 | 6.79x |
| 100 points | 450.82 | 79.28 | 5.69x |
| 200 points | 3,992.94 | 907.80 | 4.40x |

### Bottleneck distance (exact)

| Size | tda-wasm (ms) | GUDHI native (ms) | Ratio |
|---:|---:|---:|---:|
| 10 pairs | 0.18 | 0.11 | 1.68x |
| 50 pairs | 1.73 | 0.64 | 2.69x |
| 100 pairs | 4.47 | 1.02 | 4.37x |
| 200 pairs | 15.83 | 3.00 | 5.27x |
| 500 pairs | 88.12 | 8.48 | 10.39x |

### Betti curve (5 filtration values)

| Size | tda-wasm (ms) | GUDHI native (ms) | Ratio |
|---:|---:|---:|---:|
| 10 points | 0.36 | 0.02 | 17.76x |
| 50 points | 48.16 | 4.46 | 10.80x |
| 100 points | 405.16 | 45.03 | 9.00x |
| 200 points | 3,859.33 | 623.38 | 6.19x |

### Persistence landscape (level 1, 100 pts)

| Size | tda-wasm (ms) | GUDHI native (ms) | Ratio |
|---:|---:|---:|---:|
| 10 pairs | 0.07 | 0.03 | 2.93x |
| 50 pairs | 0.09 | 0.03 | 3.12x |
| 100 pairs | 0.14 | 0.04 | 3.36x |
| 200 pairs | 0.24 | 0.06 | 3.75x |
| 500 pairs | 0.42 | 0.12 | 3.37x |

### Persistence image (20x20)

| Size | tda-wasm (ms) | GUDHI native (ms) | Ratio |
|---:|---:|---:|---:|
| 10 pairs | 0.09 | 0.26 | 0.36x |
| 50 pairs | 0.15 | 0.35 | 0.43x |
| 100 pairs | 0.25 | 0.43 | 0.57x |
| 200 pairs | 0.39 | 0.58 | 0.67x |
| 500 pairs | 0.85 | 1.12 | 0.76x |

## Recorded but NOT comparable

- **Wasserstein distance**: tda-wasm implements a greedy approximation; GUDHI uses exact optimal transport (POT). Different algorithms, different answers — timing comparison is meaningless.
  - GUDHI exact (pairs: ms) — 10: 0.12 ms, 50: 0.17 ms, 100: 0.39 ms, 200: 1.31 ms, 500: 8.28 ms
  - tda-wasm greedy (pairs: ms) — 10: 0.01 ms, 50: 0.05 ms, 100: 0.11 ms, 200: 0.18 ms, 500: 0.42 ms

## Caveats

- tda-wasm timings include JS<->WASM input/output conversion on every call; native timings operate on pre-built numpy arrays. The "persistence" and "betti curve" sections additionally rebuild the simplex tree inside the timer on the wasm side only. Both asymmetries favor native GUDHI.
- Landscape/image implementations differ in grid/weighting details (GUDHI representations vs tda-wasm); same parameters, but treat these rows as order-of-magnitude comparisons.
- Single-threaded throughout. tda-wasm uses the inexact Epick_d CGAL kernel; GUDHI Python alpha complexes default to exact predicates.
