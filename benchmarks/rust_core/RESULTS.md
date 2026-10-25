# Rust core: same-input timings against GUDHI, ripser.py and CubicalRipser

> **2026-10-05:** the Rust core is now linked into the main module and the
> class methods run it (`computeRipsPersistence*`, cubical persistence of 2D
> and 3D grids); the separate wasm-bindgen module (`dist/rs`, `rust_core.ts`)
> measured below and the engine variants it was compared with are gone.
> `bench_js.mjs` now times the class methods. The numbers below are the
> 2026-10-04 run, kept as measured; the routed timings are in docs/DEVELOPMENT_HISTORY.md.

Measured 2026-10-04 on an Apple M2 Ultra (16 performance cores), macOS
26.6.2, with other work running (load average 7.3 to 11 during the run;
every benchmark is single-threaded). wasm side: Node v24.4.0 (V8), the Rust
core built by `scripts/build_rust.sh` (Rust 1.98.1, wasm-bindgen 0.2.128,
`+simd128`, wasm-opt 132 `-O3`, 215,312-byte `.wasm`) and the engine's
Emscripten build. Native side: Python 3.13.4 with gudhi 3.12.0, ripser
0.6.15, cripser 0.0.34 (which ships both `tcripser` and `cripser`), numpy
2.1.3, thread environment variables set to 1.

## How it was measured

    python benchmarks/rust_core/gen_inputs.py      # inputs -> data/ (gitignored)
    python benchmarks/rust_core/bench_py.py        # -> results_py.json
    node   benchmarks/rust_core/bench_js.mjs       # -> results_js.json (needs npm run build)
    python benchmarks/rust_core/report.py          # the table below

- **Same inputs, same problem.** `gen_inputs.py` writes raw float64 arrays
  read by both sides; the first seven are byte-identical to those of the
  2026-10-04 comparison study (same generator, seed and draw order). Every
  implementation of a case gets the same parameters. The two Rips cases
  without a threshold pass `inf` everywhere: ripser.py and GUDHI
  RipsPersistence then truncate at the enclosing radius, which the Rust core
  always does (it cuts at min(threshold, enclosing radius)), and the diagram
  is the same with or without a threshold above that radius.
- **Only the library call is timed.** The timer covers the call and its own
  result: numpy arrays from the Python libraries, the `Float64Array` from
  the Rust core (copying the input into wasm memory included), the result
  object from the engine's class methods (their embind marshalling is part of
  their API, so it stays inside). Inputs are converted once, outside the
  timer, to the type each API takes. Protocol change: an earlier version of
  this table also timed the harness's diagram summary of each result, which
  charged every library for our post-processing, the Python ones most (a
  per-row Python loop over the output, about 130 ms on the 91,363 pairs of
  the 64^3 noise volume).
- **Protocol.** Per case, 2 unmeasured warmups per implementation, then 9
  rounds in which the implementations are interleaved round-robin (order
  alternating between rounds). An implementation slower than 1 s per call is
  capped at 3 measured runs (2 if slower than 5 s). Minimum and median
  wall-clock time are reported.
- **Diagram check.** Each implementation's diagram summary (pairs per
  dimension, total finite persistence) is computed once, outside the timer,
  from its first warmup's output, and compared with the Rust core's for the
  same construction: counts must be equal and total persistence equal to
  1e-6 relative (float32 libraries differ in the seventh digit). Exact,
  value-for-value equality is asserted separately by
  `test/rust_core.test.mjs`.

## Results

| Case | Implementation | Runtime | min (ms) | median (ms) | runs | diagram vs Rust core |
|---|---|---|---:|---:|---:|---|
| Rips, 200 random 2D points, no threshold (enclosing radius), H0-H1 | **Rust core (wasm)** | wasm (Node v24.4.0) | 0.76 | 0.84 | 9 | same |
|  | GUDHI RipsPersistence | native (Python 3.13.4) | 4.08 | 4.55 | 9 | same |
|  | engine: vendored Ripser (wasm, float32) | wasm (Node v24.4.0) | 6.72 | 7.00 | 9 | same |
|  | ripser.py | native (Python 3.13.4) | 6.77 | 7.28 | 9 | same |
|  | GUDHI RipsComplex + simplex tree | native (Python 3.13.4) | 648.20 | 673.55 | 9 | same |
|  | engine: GUDHI Rips + persistence (wasm) | wasm (Node v24.4.0) | 4866.60 | 5000.46 | 2 | same |
| Rips, 1000 random 2D points, threshold 0.15, H0-H1 | **Rust core (wasm)** | wasm (Node v24.4.0) | 3.08 | 3.21 | 9 | same |
|  | GUDHI RipsPersistence | native (Python 3.13.4) | 12.42 | 14.25 | 9 | same |
|  | ripser.py | native (Python 3.13.4) | 22.32 | 27.88 | 9 | same |
|  | engine: vendored Ripser (wasm, float32) | wasm (Node v24.4.0) | 24.17 | 25.04 | 9 | same |
|  | GUDHI RipsComplex + simplex tree | native (Python 3.13.4) | 194.14 | 207.29 | 9 | same |
|  | engine: GUDHI Rips + persistence (wasm) | wasm (Node v24.4.0) | 1436.28 | 1436.45 | 3 | same |
| Rips, 500-point noisy sphere, threshold 0.5, H0-H2 | **Rust core (wasm)** | wasm (Node v24.4.0) | 1.45 | 1.53 | 9 | same |
|  | GUDHI RipsPersistence | native (Python 3.13.4) | 5.31 | 5.61 | 9 | same |
|  | ripser.py | native (Python 3.13.4) | 21.98 | 24.30 | 9 | same |
|  | engine: vendored Ripser (wasm, float32) | wasm (Node v24.4.0) | 30.77 | 31.33 | 9 | same |
|  | GUDHI RipsComplex + simplex tree | native (Python 3.13.4) | 86.05 | 100.47 | 9 | same |
|  | engine: GUDHI Rips + persistence (wasm) | wasm (Node v24.4.0) | 663.64 | 678.46 | 9 | same |
| Rips, 800-point noisy circle, no threshold (enclosing radius), H0-H1 | **Rust core (wasm)** | wasm (Node v24.4.0) | 151.16 | 156.58 | 9 | same |
|  | GUDHI RipsPersistence | native (Python 3.13.4) | 2830.16 | 2975.54 | 3 | same |
|  | ripser.py | native (Python 3.13.4) | 2963.68 | 2976.93 | 3 | same |
|  | engine: vendored Ripser (wasm, float32) | wasm (Node v24.4.0) | 3281.25 | 3675.18 | 3 | same |
| Cubical 2D, 256x256 uniform noise | **Rust core T (wasm)** | wasm (Node v24.4.0) | 3.57 | 3.81 | 9 | same |
|  | **Rust core V (wasm)** | wasm (Node v24.4.0) | 3.60 | 3.95 | 9 | same |
|  | CubicalRipser T (tcripser) | native (Python 3.13.4) | 7.52 | 9.16 | 9 | same |
|  | CubicalRipser V (cripser) | native (Python 3.13.4) | 8.28 | 9.24 | 9 | same |
|  | engine: C++ union-find V (wasm) | wasm (Node v24.4.0) | 16.93 | 18.90 | 9 | same |
|  | GUDHI CubicalComplex (V) | native (Python 3.13.4) | 54.29 | 73.61 | 9 | same |
|  | engine: GUDHI cubical T (wasm) | wasm (Node v24.4.0) | 68.06 | 82.96 | 9 | same |
|  | GUDHI CubicalComplex (T) | native (Python 3.13.4) | 71.18 | 93.00 | 9 | same |
| Cubical 2D, 1024x1024 smooth field | **Rust core T (wasm)** | wasm (Node v24.4.0) | 64.65 | 67.34 | 9 | same |
|  | **Rust core V (wasm)** | wasm (Node v24.4.0) | 65.69 | 66.98 | 9 | same |
|  | CubicalRipser V (cripser) | native (Python 3.13.4) | 125.67 | 131.49 | 9 | same |
|  | CubicalRipser T (tcripser) | native (Python 3.13.4) | 131.70 | 140.68 | 9 | same |
|  | engine: C++ union-find V (wasm) | wasm (Node v24.4.0) | 307.46 | 309.76 | 9 | same |
|  | GUDHI CubicalComplex (V) | native (Python 3.13.4) | 907.90 | 979.52 | 9 | same |
|  | GUDHI CubicalComplex (T) | native (Python 3.13.4) | 1221.97 | 1236.72 | 3 | same |
|  | engine: GUDHI cubical T (wasm) | wasm (Node v24.4.0) | 1366.11 | 1367.63 | 3 | same |
| Cubical 3D, 64^3 uniform noise | **Rust core T (wasm)** | wasm (Node v24.4.0) | 243.38 | 264.29 | 9 | same |
|  | CubicalRipser V (cripser) | native (Python 3.13.4) | 461.22 | 483.42 | 9 |  |
|  | CubicalRipser T (tcripser) | native (Python 3.13.4) | 470.94 | 477.43 | 9 | same |
|  | GUDHI CubicalComplex (V) | native (Python 3.13.4) | 1061.02 | 1078.48 | 3 |  |
|  | engine: GUDHI cubical T (wasm) | wasm (Node v24.4.0) | 1353.19 | 1361.69 | 3 | same |
|  | GUDHI CubicalComplex (T) | native (Python 3.13.4) | 1359.42 | 1364.43 | 3 | same |
| Cubical 3D, 64^3 smooth field | **Rust core T (wasm)** | wasm (Node v24.4.0) | 34.91 | 36.54 | 9 | same |
|  | CubicalRipser V (cripser) | native (Python 3.13.4) | 68.81 | 73.12 | 9 |  |
|  | CubicalRipser T (tcripser) | native (Python 3.13.4) | 84.99 | 88.18 | 9 | same |
|  | GUDHI CubicalComplex (V) | native (Python 3.13.4) | 400.41 | 473.64 | 9 |  |
|  | GUDHI CubicalComplex (T) | native (Python 3.13.4) | 570.44 | 598.29 | 9 | same |
|  | engine: GUDHI cubical T (wasm) | wasm (Node v24.4.0) | 593.20 | 607.38 | 9 | same |

## Summary: Rust core (wasm) vs the fastest native library

Minimum (median) wall-clock milliseconds; ratios of minimums (of medians).

| Case | Rust core, wasm | Fastest native | Ratio |
|---|---:|---:|---:|
| Rips, 200 points, no threshold, H0-H1 | 0.76 (0.84) | GUDHI RipsPersistence 4.08 (4.55) | 5.4x (5.4x) |
| Rips, 1000 points, t = 0.15, H0-H1 | 3.08 (3.21) | GUDHI RipsPersistence 12.42 (14.25) | 4.0x (4.4x) |
| Rips, 500-point sphere, t = 0.5, H0-H2 | 1.45 (1.53) | GUDHI RipsPersistence 5.31 (5.61) | 3.7x (3.7x) |
| Rips, 800-point circle, no threshold, H0-H1 | 151.16 (156.58) | GUDHI RipsPersistence 2830.16 (2975.54) | 18.7x (19.0x) |
| Cubical 256x256 noise, T | 3.57 (3.81) | CubicalRipser T (tcripser) 7.52 (9.16) | 2.1x (2.4x) |
| Cubical 256x256 noise, V | 3.60 (3.95) | CubicalRipser V (cripser) 8.28 (9.24) | 2.3x (2.3x) |
| Cubical 1024x1024 smooth, T | 64.65 (67.34) | CubicalRipser T (tcripser) 131.70 (140.68) | 2.0x (2.1x) |
| Cubical 1024x1024 smooth, V | 65.69 (66.98) | CubicalRipser V (cripser) 125.67 (131.49) | 1.9x (2.0x) |
| Cubical 64^3 noise, T | 243.38 (264.29) | CubicalRipser T (tcripser) 470.94 (477.43) | 1.9x (1.8x) |
| Cubical 64^3 smooth, T | 34.91 (36.54) | CubicalRipser T (tcripser) 84.99 (88.18) | 2.4x (2.4x) |

On these inputs no native library is faster than the Rust core in wasm. The
smallest margin is against CubicalRipser on the large cubical inputs: 1.9x
by minimum (1024x1024 V-construction against `cripser`, 64^3 noise against
`tcripser`) and 1.8x by median (64^3 noise against `tcripser`). Against
GUDHI RipsPersistence the margin is 3.7x to 19x.

## Notes

1. **CubicalRipser** 0.0.34 has two modules: `tcripser` computes the
   T-construction (values on top cells) and `cripser` the V-construction
   (values on vertices); each appears in the table under its construction.
   Their diagram summaries agree with GUDHI's (same construction) on every
   benchmark input, and `tcripser` matches GUDHI value for value on every T
   fixture. Observed with `cripser` 0.0.34: `cripser.computePH` on the
   one-row image `[[0, 2, 1, 3, 0.5]]` returns only (0, inf), where GUDHI's
   `CubicalComplex(vertices=...)` also gives (0.5, 3) and (1, 2) (and
   `tcripser` on the same row agrees with GUDHI's T-construction). The
   fixtures record that output and do not use `cripser` as an oracle on
   one-row images.
2. **3D V rows** (`cripser`, GUDHI `vertices=`) compute the V-construction,
   a different filtration from the T rows, so they carry no diagram check.
   The Rust core has no 3D V-construction.
3. **GUDHI RipsPersistence** (`n_jobs=1`) runs GUDHI's Ripser fork, with one
   round of edge collapse when it computes H2 or higher; for a finite
   threshold it builds the edges with a k-d tree.
4. **Where the Rust core's Rips time goes.** Distances in double precision in
   GUDHI's order (a uniform grid finds the candidate pairs for a small finite
   threshold in up to 3 dimensions), the cut at the enclosing radius, a
   bitset sweep that recognises apparent pairs with the edge-rank
   refinement, and a radix-heap reduction of the few remaining columns. H2
   and up run on the edge-collapsed filtration. For H1 alone the plain
   reduction is tried first and abandoned when one working column passes
   max(2^20, 2m) entries on low-dimensional data like this circle (128 MiB
   on fatter data, since 2026-10-05; see docs/DEVELOPMENT_HISTORY.md). On the circle that
   happens 6.4 ms in (native); the collapse then reduces 298,585 edges to
   11,550, which takes most of the remaining time (native total 117 ms,
   wasm 151 ms).
5. **The weakest case** is 3D noise: the H1 cohomology reduction has a long
   tail (measured on a 128^3 noise volume: 1% of the columns account for two
   thirds of the entries pushed from stored columns), and the wasm build is
   about 1.5x to 1.7x slower than the native build there (64^3 noise: 243 to
   264 ms wasm, about 155 ms native). Margins against CubicalRipser are
   about 2x throughout and move by about a tenth between runs on this shared
   machine (a separate spot check of bare calls on the 64^3 noise volume
   found 1.8x by minimum).
