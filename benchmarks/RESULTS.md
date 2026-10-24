# Benchmark Results (wasm-only, host hardware)

> Cross-package comparison (tda-wasm vs native Python GUDHI vs ripser.py, all
> three run back to back on this machine) lives in
> [`RESULTS_COMPARISON.md`](RESULTS_COMPARISON.md).

- Date: 2026-08-28
- Machine: Apple M2 Ultra, 128 GB RAM (macOS 26.5.2, Darwin 25.5.0)
- Node: v24.4.0
- Toolchain: emsdk 4.0.15, GUDHI 3.11.0 headers, vendored Geogram Delaunay PSM
  — **no CGAL**. Build: `BUILD_MODE=release` (`-O3`, SIMD, native WASM
  exceptions, assertions off), C++20.
- Methodology: 2 warmup iterations, median of 5 measured runs, wall clock
  (`performance.now()`), single process
- Raw data: `benchmark_results_wasm.json` (its `metadata.build` block is
  written by `scripts/build_ph.sh`, so the toolchain line above is recorded by
  the build rather than maintained by hand)

## Reading this table against the 2026-06 numbers

The previous table (reproduced at the bottom) was measured on **2026-06-11**
against the GPL, CGAL-backed v0.1.0 build. Two things changed between then and
now, and only one of them is this release's doing:

1. **v0.2.0 changed algorithms.** CGAL is gone (alpha/Čech/bottleneck/witness
   now come from `src/geom` over Geogram), Rips is GUDHI `Rips_complex` instead
   of a manual simplex-tree expansion, Wasserstein defaults to Hera optimal
   transport instead of greedy matching, and the `persistence_dim_max` fix
   (issues #2/#3) means the persistence rows now count many more pairs.
2. **The 2026-06 run predates the release-flag optimization.** Commit
   `cbbca1b0` (SIMD, `ASSERTIONS=0`, native WASM exceptions) landed on
   2026-06-12, one day *after* that measurement.

So the only row below where an old-vs-new ratio isolates a single change is
the alpha complex, and even there the flags differ. Every other cross-table
comparison conflates at least two changes. Treat the old table as a historical
record of a different binary, not as a controlled baseline.

## Alpha complex: the one controlled comparison

Weighted alpha at 500 points, same generator, same methodology, same machine,
same Node:

| Build | Median ms | vs CGAL v0.1.0 |
|---|---:|---:|
| v0.1.0, CGAL 6.1 (2026-06-11, pre release-flag optimization) | 39.42 | 1.00x |
| v0.2.0 CGAL-free, before the sweep rewrite (commit `6e861033`) | 40.60 | 1.03x |
| v0.2.0 CGAL-free, after the sweep rewrite | 22.85 | **0.58x** |

The middle row is the honest answer to "did dropping CGAL cost us alpha
performance": measured on this machine it cost about 3%, not the ~1.6x that
had been assumed. The last row is after replacing the filtration sweep's
`std::map<std::vector<int>, double>` bookkeeping with per-dimension sorted
arrays and a precomputed facet table.

Native C++ (no WASM, no JS marshalling, clang -O3), which isolates the sweep
better because it excludes embind conversion of the result:

| Points | Before (ms) | After (ms) | Speedup |
|---:|---:|---:|---:|
| 500 | 23.478 | 8.228 | 2.85x |
| 1000 | 50.987 | 17.826 | 2.86x |
| 2000 | 111.263 | 37.861 | 2.94x |

Profile that motivated the change (native, n=500): Geogram triangulation
1.118 ms, filtration sweep 21.980 ms. The geometry was never the problem.

Simplex counts are unchanged at every size (107 / 1,015 / 2,323 / 5,061 /
13,407), and the alpha and Čech oracle fixtures recorded from the CGAL build
still match exactly.

## 1. Rips complex construction (2D points, maxEdgeLength=2.0, max dim 2)

| Points | Simplices | Median ms | Throughput (pts/s) |
|-------:|----------:|----------:|-------------------:|
| 10 | 175 | 0.36 | 27,555 |
| 50 | 20,875 | 22.29 | 2,243 |
| 100 | 166,750 | 164.76 | 607 |
| 200 | 1,333,500 | 1,356.03 | 147 |

Caveat: maxEdgeLength=2.0 over unit-square points yields the complete
2-skeleton, so simplex count grows as C(n,3); time is roughly linear in simplex
count (~1.0M simplices/s). n=500 (~20.7M simplices) omitted.

## 2. Weighted alpha complex (3D points, weight=0)

| Points | Simplices | Median ms | Throughput (pts/s) |
|-------:|----------:|----------:|-------------------:|
| 10 | 107 | 0.20 | 50,146 |
| 50 | 1,015 | 1.85 | 27,089 |
| 100 | 2,323 | 3.91 | 25,591 |
| 200 | 5,061 | 8.31 | 24,078 |
| 500 | 13,407 | 22.85 | 21,880 |

Timing is end to end through `computeWeightedAlphaComplex`, so it includes
embind marshalling of every simplex back to JS.

## 3. Cubical complex (2D image)

| Image | Cells | Median ms | Throughput (cells/s) |
|------:|------:|----------:|---------------------:|
| 10x10 | 100 | 0.40 | 250,183 |
| 20x20 | 400 | 1.43 | 278,786 |
| 50x50 | 2,500 | 8.27 | 302,377 |
| 100x100 | 10,000 | 35.30 | 283,305 |

Linear scaling; throughput flat at ~280k cells/s.

## 4. Persistent homology (Z/2Z; input from Rips above, construction excluded)

| Points | Simplices | Pairs | Median ms |
|-------:|----------:|------:|----------:|
| 10 | 175 | 94 | 0.42 |
| 50 | 20,875 | 18,479 | 33.60 |
| 100 | 166,750 | 156,967 | 267.03 |
| 200 | 1,333,500 | 1,293,941 | 2,448.87 |

~545k simplices/s at the largest size. Includes JS->WASM simplex conversion of
the input complex on every call. Pair counts are far higher than the 2026-06
table because that run predates the `persistence_dim_max` fix, which had been
silently dropping top-dimension homology.

## 4b. Rips end to end (points -> diagram)

| Points | Pairs | Median ms |
|-------:|------:|----------:|
| 10 | 94 | 0.44 |
| 50 | 18,479 | 53.61 |
| 100 | 156,967 | 439.72 |
| 200 | 1,293,941 | 3,934.31 |

## 5. Bottleneck distance (exact)

| Pairs | Median ms |
|------:|----------:|
| 10 | 0.04 |
| 50 | 0.45 |
| 100 | 1.60 |
| 200 | 7.23 |
| 500 | 49.33 |

Roughly quadratic in diagram size, as expected for the matching algorithm.
This is the exact historical `src/geom/bottleneck.hpp` implementation (Hopcroft-Karp
feasibility over a binary-searched threshold), not GUDHI's CGAL-dependent one.
(Replaced on 2026-10-05 by the Rust core's exact solver, same values; routed
timings in docs/DEVELOPMENT_HISTORY.md and `benchmarks/engine_routing/`.)

## 6. Wasserstein distance (q=2, Hera optimal transport)

| Pairs | Median ms |
|------:|----------:|
| 10 | 0.32 |
| 50 | 2.82 |
| 100 | 9.08 |
| 200 | 31.64 |
| 500 | 108.11 |

This was the **default** path when measured: Hera's auction-based optimal
transport at its default 0.01 relative-error tolerance. Since 2026-10-05 the
default is exact (the Rust core's network simplex); routed timings are in
docs/DEVELOPMENT_HISTORY.md and `benchmarks/engine_routing/`. The 2026-06 table measured the
old greedy matching, which was ~250x faster and answered a different question;
that algorithm is still reachable through the explicitly named `*Greedy`
methods.

## 7. Betti curve (5 filtration values; input complex construction excluded)

| Points | Median ms |
|-------:|----------:|
| 10 | 0.23 |
| 50 | 28.57 |
| 100 | 242.08 |
| 200 | 2,303.38 |

Cost mirrors persistence computation (dominated by it internally).

## 8. Persistence landscape (level 1, 100 evaluation points)

| Pairs | Median ms |
|------:|----------:|
| 10 | 0.04 |
| 50 | 0.07 |
| 100 | 0.12 |
| 200 | 0.21 |
| 500 | 0.37 |

## 9. Persistence image (20x20, sigma 0.1)

| Pairs | Median ms |
|------:|----------:|
| 10 | 0.06 |
| 50 | 0.11 |
| 100 | 0.20 |
| 200 | 0.35 |
| 500 | 0.80 |

## Notes

- Single-threaded. Triangulation combinatorics use Geogram's exact predicates;
  filtration values are double precision. See the precision and reproducibility
  notes in `WASM_HONESTY.md` — in particular, output on exactly cospherical
  input is not bit-reproducible between calls.
- A WASM heap leak in the wrapper's simplex result conversion (undeleted embind
  `SimplexData` and `vertices` handles, ~50 MB leaked per Rips call at n=100)
  was found while running this suite with repeated iterations and fixed in
  `src/persistent_cohomology.ts` (`convertVectorSimplexData`) back in June.
  Before that fix, the n=200 sections aborted at the 2 GB WASM memory limit.

---

## Appendix: superseded 2026-06-11 measurements (CGAL build)

Kept for the record, not re-runnable: the binary they describe statically
linked CGAL 6.1 and no longer exists in this tree. Same machine (Apple M2
Ultra) and same Node (v24.4.0), but **emsdk 4.0.15 / GUDHI 3.11 / CGAL 6.1**,
and measured one day before the release build flags (SIMD, `ASSERTIONS=0`,
native WASM exceptions) were enabled. The persistence, Betti-curve and
end-to-end rows also predate the `persistence_dim_max` fix and undercount
pairs.

| Operation | Size | Median ms (2026-06-11, CGAL) |
|---|---:|---:|
| Rips construction | 10 / 50 / 100 / 200 pts | 0.69 / 30.23 / 228.14 / 1,877.41 |
| Weighted alpha | 10 / 50 / 100 / 200 / 500 pts | 0.30 / 2.74 / 6.04 / 13.74 / 39.42 |
| Cubical | 10x10 / 20x20 / 50x50 / 100x100 | 0.66 / 2.51 / 14.66 / 62.41 |
| Persistence | 10 / 50 / 100 / 200 pts | 0.40 / 36.27 / 300.49 / 2,492.42 |
| Bottleneck | 10 / 50 / 100 / 200 / 500 pairs | 0.14 / 1.47 / 3.56 / 12.46 / 65.62 |
| Wasserstein (greedy, not OT) | 10 / 50 / 100 / 200 / 500 pairs | 0.01 / 0.04 / 0.10 / 0.15 / 0.39 |
| Betti curve | 10 / 50 / 100 / 200 pts | 0.29 / 35.74 / 297.28 / 2,588.55 |
| Landscape | 10 / 50 / 100 / 200 / 500 pairs | 0.07 / 0.08 / 0.12 / 0.21 / 0.39 |
| Persistence image | 10 / 50 / 100 / 200 / 500 pairs | 0.08 / 0.15 / 0.21 / 0.41 / 0.81 |

That run recorded "Native Python GUDHI comparison: not run — module not
installed". Python GUDHI 3.12.0 is installed on this machine now, so
`RESULTS_COMPARISON.md` has real cross-package numbers.
