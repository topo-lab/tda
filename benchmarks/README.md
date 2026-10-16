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
| 6 | Wasserstein distance (q=2) | 10, 50, 100, 200, 500 pairs | exact on both sides since 2026-10-05 (WASM: network simplex of the Rust core; Python GUDHI: POT). Builds before that used Hera's auction at a 0.01 relative error |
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

Rips-type ellipsoid complex benchmark (separate script; it reports per-pair
solver cost, which is not comparable to the whole-complex timings above):

```bash
node benchmarks/benchmark_ellipsoid.mjs --json benchmarks/benchmark_results_ellipsoid.json
```

Output: [RESULTS_ELLIPSOID.md](RESULTS_ELLIPSOID.md)

Zigzag persistence benchmark (separate script; sliding-window, oscillating and
insert-only zigzag filtrations generated from the committed clouds by
`test/fixtures/zigzag_filtrations.mjs`, which the differential test shares):

```bash
node --expose-gc benchmarks/benchmark_zigzag.mjs --json benchmarks/benchmark_results_zigzag.json
```

Output and reading: [docs/ZIGZAG_BACKEND.md](../docs/ZIGZAG_BACKEND.md)

Native Python benchmark (optional; requires `pip install gudhi numpy`):

```bash
python3 benchmarks/benchmark_native.py
```

Output: `benchmarks/benchmark_results_native.json`

ripser.py benchmark (optional; requires `pip install ripser`):

```bash
python3 benchmarks/benchmark_ripser.py
```

Output: `benchmarks/benchmark_results_ripser.json`

Console comparison (requires the wasm and native JSON files):

```bash
python3 benchmarks/compare_results.py
```

`RESULTS_COMPARISON.md` (requires all three JSON files):

```bash
python3 benchmarks/make_comparison_md.py
```

`run_in_container.sh` + `Dockerfile.bench` run all four steps in a Linux
container. That is not required — running the three scripts directly on the
host works and is how the current numbers were produced. What matters is that
all three JSONs come from the same machine in the same session; the generated
report records the platform it saw.

The toolchain line in the report is derived, not hand-maintained:
`scripts/build_wasm.sh` writes `dist/build_info.json` (Rust, wasm-bindgen
and wasm-opt versions, sizes; until 2026-10-16 `scripts/build_ph.sh` wrote
the emsdk version and build mode there) and `benchmark_wasm.mjs` copies it
into the result JSON's `metadata.build`.

## Results

See [RESULTS.md](RESULTS.md) for measured numbers and
[RESULTS_COMPARISON.md](RESULTS_COMPARISON.md) for the cross-package tables.
[engine_routing/RESULTS.md](engine_routing/RESULTS.md) has the before/after
timings and peak memory of every method the 2026-10-05 engine routing
changed (`node benchmarks/engine_routing/bench.mjs <before-dist> <after-dist>`).
[RESULTS_ELLIPSOID.md](RESULTS_ELLIPSOID.md) covers the ellipsoid complex,
including baselines against the paper's own reference implementation.
[ladder_decomposition/](ladder_decomposition/README.md) compares the CL(4)
decomposition of `tda-wasm/ladder` with commutazzio's (agreement and
timings, [RESULTS.md](ladder_decomposition/RESULTS.md)); commutazzio is
installed without fzzpy, so FZZ is not installed and never runs there.

## Caveats

- WASM build is single-threaded. Alpha/Čech geometry comes from `src/geom`
  over the Rust core's regular triangulations (the vendored Geogram Delaunay
  PSM until 2026-10-15, at the time of the results below): triangulation
  combinatorics use exact predicates, filtration values are double
  precision. No
  CGAL. Rips and 2D/3D cubical persistence and the diagram distances come
  from the Rust core (`rust/tda-core`), linked into the same module.
- Wasserstein in WASM is exact since 2026-10-05 (before: Hera's auction at a
  0.01 relative error). The greedy matching is still reachable through the
  explicitly named `*Greedy` methods and is faster and much less accurate.
- The Rips benchmark's maxEdgeLength=2.0 produces a complete complex on
  unit-square data, so cost scales as C(n,3); this stresses raw simplex
  throughput rather than realistic sparse complexes.

## Adding benchmarks

1. Add the operation to `benchmark_wasm.mjs` (use the `timeMedian` helper).
2. Add the corresponding operation to `benchmark_native.py` with the same
   parameters and seed.
3. Add the result key to `compare_results.py`.
