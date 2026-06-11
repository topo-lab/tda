# Performance Benchmarks

Benchmarks for tda-wasm (WebAssembly), with an optional comparison against
native Python GUDHI.

## What is measured

| # | Operation | Sizes | Notes |
|---|-----------|-------|-------|
| 1 | Rips complex construction | 10, 50, 100, 200 points (2D) | maxEdgeLength=2.0 over unit square gives a complete 2-skeleton, C(n,3) triangles; 500 omitted (~20.7M simplices) |
| 2 | Weighted alpha complex (3D) | 10, 50, 100, 200, 500 points | weight = 0 |
| 3 | Cubical complex (2D image) | 10x10, 20x20, 50x50, 100x100 pixels | |
| 4 | Persistent homology | 10, 50, 100, 200 points | timing excludes Rips construction |
| 5 | Bottleneck distance | 10, 50, 100, 200, 500 pairs | exact |
| 6 | Wasserstein distance (q=2) | 10, 50, 100, 200, 500 pairs | WASM uses greedy matching; Python GUDHI uses exact optimal transport — timings not directly comparable |
| 7 | Betti curve | 10, 50, 100, 200 points | 5 filtration values |
| 8 | Persistence landscape | 10, 50, 100, 200, 500 pairs | 100 evaluation points |
| 9 | Persistence image | 10, 50, 100, 200, 500 pairs | 20x20 resolution |

Inputs are generated with a fixed seed (42) for reproducibility. The JS side
uses an LCG; the Python side uses `np.random.seed(42)` — point sets are
deterministic per side but not identical across sides.

## Methodology

Each measurement runs 2 unmeasured warmup iterations, then 5 measured
iterations; `duration_ms` in the output is the **median** wall-clock time
(`min_ms` and `runs` are also recorded). Configuration: max simplex
dimension 2, coefficient field Z/2Z, Wasserstein q=2, image sigma 0.1.

## Running

WASM benchmark (requires built `dist/`; run `npm run build` if missing):

```bash
node benchmarks/benchmark_wasm.mjs
```

Output: `benchmarks/benchmark_results_wasm.json`

Native Python benchmark (optional; requires `pip install gudhi numpy`):

```bash
python3 benchmarks/benchmark_native.py
```

Output: `benchmarks/benchmark_results_native.json`

Comparison (requires both JSON files):

```bash
python3 benchmarks/compare_results.py
```

## Results

See [RESULTS.md](RESULTS.md) for measured numbers.

## Caveats

- WASM build uses the inexact `Epick_d` CGAL kernel and is single-threaded.
- Wasserstein in WASM is a greedy approximation, not exact optimal transport.
- The Rips benchmark's maxEdgeLength=2.0 produces a complete complex on
  unit-square data, so cost scales as C(n,3); this stresses raw simplex
  throughput rather than realistic sparse complexes.

## Adding benchmarks

1. Add the operation to `benchmark_wasm.mjs` (use the `timeMedian` helper).
2. Add the corresponding operation to `benchmark_native.py` with the same
   parameters and seed.
3. Add the result key to `compare_results.py`.
