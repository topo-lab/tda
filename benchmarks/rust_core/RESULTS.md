# Rust core: same-input timings against GUDHI, ripser.py and CubicalRipser

Measured 2026-10-04 on an Apple M2 Ultra (16 performance cores), macOS
26.6.2, with other work running (load average 7.5 to 11.5 during the run;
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
- **Protocol.** Per case, 2 unmeasured warmups per implementation, then 9
  rounds in which the implementations are interleaved round-robin (order
  alternating between rounds). An implementation slower than 1 s per call is
  capped at 3 measured runs (2 if slower than 5 s). Minimum and median
  wall-clock time are reported.
- **Compute only.** Inputs are converted once, outside the timer, to the type
  each API takes (`Float64Array` for the Rust core, `number[]` for the
  class methods, numpy arrays for Python). Building the result is inside the
  timer; for the engine's class methods that includes their embind
  marshalling, which is large for big diagrams.
- **Diagram check.** Every row's diagram summary (pairs per dimension, total
  finite persistence) is compared with the Rust core's for the same
  construction: counts must be equal and total persistence equal to 1e-6
  relative (float32 libraries differ in the seventh digit). Exact,
  value-for-value equality is asserted separately by
  `test/rust_core.test.mjs`.

## Results

| Case | Implementation | Runtime | min (ms) | median (ms) | runs | diagram vs Rust core |
|---|---|---|---:|---:|---:|---|
| Rips, 200 random 2D points, no threshold (enclosing radius), H0-H1 | **Rust core (wasm)** | wasm (Node v24.4.0) | 0.76 | 0.89 | 9 | same |
|  | GUDHI RipsPersistence | native (Python 3.13.4) | 4.35 | 4.63 | 9 | same |
|  | engine: vendored Ripser (wasm, float32) | wasm (Node v24.4.0) | 6.69 | 7.09 | 9 | same |
|  | ripser.py | native (Python 3.13.4) | 6.98 | 7.41 | 9 | same |
|  | GUDHI RipsComplex + simplex tree | native (Python 3.13.4) | 633.92 | 659.90 | 9 | same |
|  | engine: GUDHI Rips + persistence (wasm) | wasm (Node v24.4.0) | 4855.64 | 4860.27 | 2 | same |
| Rips, 1000 random 2D points, threshold 0.15, H0-H1 | **Rust core (wasm)** | wasm (Node v24.4.0) | 3.06 | 3.14 | 9 | same |
|  | GUDHI RipsPersistence | native (Python 3.13.4) | 15.11 | 16.00 | 9 | same |
|  | engine: vendored Ripser (wasm, float32) | wasm (Node v24.4.0) | 23.41 | 23.73 | 9 | same |
|  | ripser.py | native (Python 3.13.4) | 27.81 | 29.66 | 9 | same |
|  | GUDHI RipsComplex + simplex tree | native (Python 3.13.4) | 204.17 | 218.88 | 9 | same |
|  | engine: GUDHI Rips + persistence (wasm) | wasm (Node v24.4.0) | 1432.36 | 1435.82 | 3 | same |
| Rips, 500-point noisy sphere, threshold 0.5, H0-H2 | **Rust core (wasm)** | wasm (Node v24.4.0) | 1.43 | 1.57 | 9 | same |
|  | GUDHI RipsPersistence | native (Python 3.13.4) | 5.92 | 6.23 | 9 | same |
|  | ripser.py | native (Python 3.13.4) | 22.95 | 23.90 | 9 | same |
|  | engine: vendored Ripser (wasm, float32) | wasm (Node v24.4.0) | 30.78 | 31.35 | 9 | same |
|  | GUDHI RipsComplex + simplex tree | native (Python 3.13.4) | 94.80 | 98.11 | 9 | same |
|  | engine: GUDHI Rips + persistence (wasm) | wasm (Node v24.4.0) | 651.63 | 658.71 | 9 | same |
| Rips, 800-point noisy circle, no threshold (enclosing radius), H0-H1 | **Rust core (wasm)** | wasm (Node v24.4.0) | 167.87 | 169.58 | 9 | same |
|  | GUDHI RipsPersistence | native (Python 3.13.4) | 2952.28 | 2977.87 | 3 | same |
|  | ripser.py | native (Python 3.13.4) | 3099.31 | 3108.70 | 3 | same |
|  | engine: vendored Ripser (wasm, float32) | wasm (Node v24.4.0) | 3610.37 | 3743.45 | 3 | same |
| Cubical 2D, 256x256 uniform noise | **Rust core V (wasm)** | wasm (Node v24.4.0) | 3.88 | 4.07 | 9 | same |
|  | **Rust core T (wasm)** | wasm (Node v24.4.0) | 3.91 | 4.09 | 9 | same |
|  | engine: C++ union-find V (wasm) | wasm (Node v24.4.0) | 17.11 | 18.24 | 9 | same |
|  | CubicalRipser T (tcripser) | native (Python 3.13.4) | 34.15 | 34.89 | 9 | same |
|  | CubicalRipser V (cripser) | native (Python 3.13.4) | 34.29 | 35.02 | 9 | same |
|  | engine: GUDHI cubical T (wasm) | wasm (Node v24.4.0) | 73.29 | 78.44 | 9 | same |
|  | GUDHI CubicalComplex (V) | native (Python 3.13.4) | 91.35 | 94.90 | 9 | same |
|  | GUDHI CubicalComplex (T) | native (Python 3.13.4) | 112.63 | 115.68 | 9 | same |
| Cubical 2D, 1024x1024 smooth field | **Rust core V (wasm)** | wasm (Node v24.4.0) | 68.35 | 74.67 | 9 | same |
|  | **Rust core T (wasm)** | wasm (Node v24.4.0) | 69.61 | 75.13 | 9 | same |
|  | engine: C++ union-find V (wasm) | wasm (Node v24.4.0) | 308.93 | 318.58 | 9 | same |
|  | CubicalRipser V (cripser) | native (Python 3.13.4) | 506.75 | 520.47 | 9 | same |
|  | CubicalRipser T (tcripser) | native (Python 3.13.4) | 514.20 | 526.04 | 9 | same |
|  | engine: GUDHI cubical T (wasm) | wasm (Node v24.4.0) | 1316.82 | 1324.87 | 3 | same |
|  | GUDHI CubicalComplex (V) | native (Python 3.13.4) | 1328.01 | 1452.44 | 3 | same |
|  | GUDHI CubicalComplex (T) | native (Python 3.13.4) | 1798.99 | 1807.18 | 3 | same |
| Cubical 3D, 64^3 uniform noise | **Rust core T (wasm)** | wasm (Node v24.4.0) | 207.50 | 246.45 | 9 | same |
|  | CubicalRipser T (tcripser) | native (Python 3.13.4) | 535.65 | 560.76 | 9 | same |
|  | CubicalRipser V (cripser) | native (Python 3.13.4) | 549.91 | 563.66 | 9 |  |
|  | GUDHI CubicalComplex (V) | native (Python 3.13.4) | 1135.90 | 1162.32 | 3 |  |
|  | engine: GUDHI cubical T (wasm) | wasm (Node v24.4.0) | 1191.31 | 1250.94 | 3 | same |
|  | GUDHI CubicalComplex (T) | native (Python 3.13.4) | 1406.88 | 1418.83 | 3 | same |
| Cubical 3D, 64^3 smooth field | **Rust core T (wasm)** | wasm (Node v24.4.0) | 32.99 | 34.83 | 9 | same |
|  | CubicalRipser V (cripser) | native (Python 3.13.4) | 77.30 | 82.17 | 9 |  |
|  | CubicalRipser T (tcripser) | native (Python 3.13.4) | 91.50 | 96.38 | 9 | same |
|  | GUDHI CubicalComplex (V) | native (Python 3.13.4) | 462.54 | 481.37 | 9 |  |
|  | engine: GUDHI cubical T (wasm) | wasm (Node v24.4.0) | 553.29 | 575.02 | 9 | same |
|  | GUDHI CubicalComplex (T) | native (Python 3.13.4) | 578.05 | 599.25 | 9 | same |

## Summary: Rust core (wasm) vs the fastest native library

Minimum (median) wall-clock milliseconds; the ratio is of minimums.

| Case | Rust core, wasm | Fastest native | Ratio |
|---|---:|---:|---:|
| Rips, 200 points, no threshold, H0-H1 | 0.76 (0.89) | GUDHI RipsPersistence 4.35 (4.63) | 5.7x faster |
| Rips, 1000 points, t = 0.15, H0-H1 | 3.06 (3.14) | GUDHI RipsPersistence 15.11 (16.00) | 4.9x faster |
| Rips, 500-point sphere, t = 0.5, H0-H2 | 1.43 (1.57) | GUDHI RipsPersistence 5.92 (6.23) | 4.1x faster |
| Rips, 800-point circle, no threshold, H0-H1 | 167.87 (169.58) | GUDHI RipsPersistence 2952.28 (2977.87) | 17.6x faster |
| Cubical 256x256 noise, T | 3.91 (4.09) | CubicalRipser T (tcripser) 34.15 (34.89) | 8.7x faster |
| Cubical 256x256 noise, V | 3.88 (4.07) | CubicalRipser V (cripser) 34.29 (35.02) | 8.8x faster |
| Cubical 1024x1024 smooth, T | 69.61 (75.13) | CubicalRipser T (tcripser) 514.20 (526.04) | 7.4x faster |
| Cubical 1024x1024 smooth, V | 68.35 (74.67) | CubicalRipser V (cripser) 506.75 (520.47) | 7.4x faster |
| Cubical 64^3 noise, T | 207.50 (246.45) | CubicalRipser T (tcripser) 535.65 (560.76) | 2.6x faster |
| Cubical 64^3 smooth, T | 32.99 (34.83) | CubicalRipser T (tcripser) 91.50 (96.38) | 2.8x faster |

On these inputs no native library is faster than the Rust core in wasm. The
margin is smallest on volumes, against tcripser: 2.6x on 64^3 noise (2.3x by
median) and 2.8x on the smooth volume.

## Notes

1. **CubicalRipser** 0.0.34 has two modules: `tcripser` computes the
   T-construction (values on top cells) and `cripser` the V-construction
   (values on vertices); each appears in the table under its construction.
   Their diagram summaries agree with GUDHI's (same construction) on every
   benchmark input, and `tcripser` matches GUDHI value for value on every T
   fixture. Observed with `cripser`
   0.0.34: `cripser.computePH` on the one-row image `[[0, 2, 1, 3, 0.5]]`
   returns only (0, inf), where GUDHI's `CubicalComplex(vertices=...)` also
   gives (0.5, 3) and (1, 2) (and `tcripser` on the same row agrees with
   GUDHI's T-construction). The fixtures record that output and do not use
   `cripser` as an oracle on one-row images.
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
   max(2^20, 2m) entries. On the circle that happens 6.4 ms in (native);
   the collapse then reduces 298,585 edges to 11,550, which takes most of
   the remaining time (native total 117 ms, wasm 168 ms).
5. **The weakest case** is 3D noise: the H1 cohomology reduction has a long
   tail (measured on a 128^3 noise volume: 1% of the columns account for two
   thirds of the entries pushed from stored columns), the wasm build is
   about 1.3x to 1.6x slower than the native build there (64^3 noise: 208 to
   246 ms wasm, about 155 ms native), and the margin over tcripser is the
   smallest in the table.
