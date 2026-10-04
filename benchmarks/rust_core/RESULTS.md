# Rust core: same-input timings against GUDHI, ripser.py and CubicalRipser

Measured 2026-10-04 on an Apple M2 Ultra (16 performance cores), macOS
26.6.2, with other work running (load average 11 to 18 during the run;
every benchmark is single-threaded). wasm side: Node v24.4.0 (V8), the Rust
core built by `scripts/build_rust.sh` (Rust 1.98.1, wasm-bindgen 0.2.128,
`+simd128`, wasm-opt 132 `-O3`, 215,312-byte `.wasm`) and the engine's
Emscripten build. Native side: Python 3.13.4 with gudhi 3.12.0, ripser
0.6.15, cripser 0.0.34, numpy 2.1.3, thread environment variables set to 1.

## How it was measured

    python benchmarks/rust_core/gen_inputs.py      # inputs -> data/ (gitignored)
    python benchmarks/rust_core/bench_py.py        # -> results_py.json
    node   benchmarks/rust_core/bench_js.mjs       # -> results_js.json (needs npm run build)
    python benchmarks/rust_core/report.py          # the table below

- **Same inputs.** `gen_inputs.py` writes raw float64 arrays read by both
  sides. The first seven arrays are byte-identical to those of the
  2026-10-04 comparison study (same generator, seed and draw order).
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
  finite persistence) is compared with the Rust core's: counts must be equal
  and total persistence equal to 1e-6 relative (float32 libraries differ in
  the seventh digit). Exact, value-for-value equality is asserted separately
  by `test/rust_core.test.mjs`.

## Results

| Case | Implementation | Runtime | min (ms) | median (ms) | runs | diagram vs Rust core |
|---|---|---|---:|---:|---:|---|
| Rips, 200 random 2D points, threshold 2.0 (complete), H0-H1 | **Rust core (wasm)** | wasm (Node v24.4.0) | 0.75 | 0.79 | 9 | same |
|  | GUDHI RipsPersistence | native (Python 3.13.4) | 6.81 | 7.25 | 9 | same |
|  | ripser.py | native (Python 3.13.4) | 8.45 | 9.00 | 9 | same |
|  | engine: vendored Ripser (wasm, float32) | wasm (Node v24.4.0) | 9.73 | 9.92 | 9 | same |
|  | GUDHI RipsComplex + simplex tree | native (Python 3.13.4) | 659.13 | 699.06 | 9 | same |
|  | engine: GUDHI Rips + persistence (wasm) | wasm (Node v24.4.0) | 4810.96 | 4847.34 | 2 | same |
| Rips, 1000 random 2D points, threshold 0.15, H0-H1 | **Rust core (wasm)** | wasm (Node v24.4.0) | 3.04 | 3.14 | 9 | same |
|  | GUDHI RipsPersistence | native (Python 3.13.4) | 14.73 | 16.23 | 9 | same |
|  | engine: vendored Ripser (wasm, float32) | wasm (Node v24.4.0) | 23.24 | 23.73 | 9 | same |
|  | ripser.py | native (Python 3.13.4) | 28.56 | 31.94 | 9 | same |
|  | GUDHI RipsComplex + simplex tree | native (Python 3.13.4) | 220.88 | 234.47 | 9 | same |
|  | engine: GUDHI Rips + persistence (wasm) | wasm (Node v24.4.0) | 1409.52 | 1417.76 | 3 | same |
| Rips, 500-point noisy sphere, threshold 0.5, H0-H2 | **Rust core (wasm)** | wasm (Node v24.4.0) | 1.43 | 1.56 | 9 | same |
|  | GUDHI RipsPersistence | native (Python 3.13.4) | 5.86 | 6.78 | 9 | same |
|  | ripser.py | native (Python 3.13.4) | 22.53 | 24.99 | 9 | same |
|  | engine: vendored Ripser (wasm, float32) | wasm (Node v24.4.0) | 30.58 | 31.28 | 9 | same |
|  | GUDHI RipsComplex + simplex tree | native (Python 3.13.4) | 98.15 | 102.61 | 9 | same |
|  | engine: GUDHI Rips + persistence (wasm) | wasm (Node v24.4.0) | 641.57 | 659.88 | 9 | same |
| Rips, 800-point noisy circle, no threshold (enclosing radius), H0-H1 | **Rust core (wasm)** | wasm (Node v24.4.0) | 150.63 | 150.96 | 9 | same |
|  | GUDHI RipsPersistence | native (Python 3.13.4) | 2831.79 | 3038.38 | 3 | same |
|  | ripser.py | native (Python 3.13.4) | 3067.91 | 3132.83 | 3 | same |
|  | engine: vendored Ripser (wasm, float32) | wasm (Node v24.4.0) | 3088.71 | 3382.75 | 3 | same |
| Cubical 2D, 256x256 uniform noise | **Rust core T (wasm)** | wasm (Node v24.4.0) | 3.90 | 4.09 | 9 | same |
|  | **Rust core V (wasm)** | wasm (Node v24.4.0) | 3.92 | 4.21 | 9 | same |
|  | engine: C++ union-find V (wasm) | wasm (Node v24.4.0) | 17.19 | 17.81 | 9 | same |
|  | CubicalRipser (top_dim=True; wrong output in 0.0.34) | native (Python 3.13.4) | 20.40 | 23.73 | 9 | wrong diagram (see note) |
|  | CubicalRipser (V) | native (Python 3.13.4) | 36.09 | 38.68 | 9 | same |
|  | engine: GUDHI cubical T (wasm) | wasm (Node v24.4.0) | 68.81 | 80.90 | 9 | same |
|  | GUDHI CubicalComplex (V) | native (Python 3.13.4) | 89.94 | 109.62 | 9 | same |
|  | GUDHI CubicalComplex (T) | native (Python 3.13.4) | 108.28 | 129.40 | 9 | same |
| Cubical 2D, 1024x1024 smooth field | **Rust core V (wasm)** | wasm (Node v24.4.0) | 69.00 | 75.26 | 9 | same |
|  | **Rust core T (wasm)** | wasm (Node v24.4.0) | 72.40 | 75.30 | 9 | same |
|  | CubicalRipser (top_dim=True; wrong output in 0.0.34) | native (Python 3.13.4) | 311.66 | 316.86 | 9 | wrong diagram (see note) |
|  | engine: C++ union-find V (wasm) | wasm (Node v24.4.0) | 312.17 | 314.17 | 9 | same |
|  | CubicalRipser (V) | native (Python 3.13.4) | 512.49 | 518.30 | 9 | same |
|  | engine: GUDHI cubical T (wasm) | wasm (Node v24.4.0) | 1314.98 | 1355.56 | 3 | same |
|  | GUDHI CubicalComplex (V) | native (Python 3.13.4) | 1438.69 | 1478.10 | 3 | same |
|  | GUDHI CubicalComplex (T) | native (Python 3.13.4) | 1652.45 | 1786.38 | 3 | same |
| Cubical 3D, 64^3 uniform noise | CubicalRipser (top_dim=True; wrong output in 0.0.34) | native (Python 3.13.4) | 130.51 | 132.01 | 9 | wrong diagram (see note) |
|  | **Rust core T (wasm)** | wasm (Node v24.4.0) | 235.40 | 253.36 | 9 | same |
|  | CubicalRipser (V) | native (Python 3.13.4) | 549.08 | 558.38 | 9 |  |
|  | GUDHI CubicalComplex (V) | native (Python 3.13.4) | 1115.52 | 1126.71 | 3 |  |
|  | engine: GUDHI cubical T (wasm) | wasm (Node v24.4.0) | 1244.88 | 1252.45 | 3 | same |
|  | GUDHI CubicalComplex (T) | native (Python 3.13.4) | 1404.75 | 1406.48 | 3 | same |
| Cubical 3D, 64^3 smooth field | **Rust core T (wasm)** | wasm (Node v24.4.0) | 33.96 | 35.44 | 9 | same |
|  | CubicalRipser (V) | native (Python 3.13.4) | 70.55 | 79.11 | 9 |  |
|  | CubicalRipser (top_dim=True; wrong output in 0.0.34) | native (Python 3.13.4) | 116.80 | 119.45 | 9 | wrong diagram (see note) |
|  | GUDHI CubicalComplex (V) | native (Python 3.13.4) | 413.78 | 469.69 | 9 |  |
|  | engine: GUDHI cubical T (wasm) | wasm (Node v24.4.0) | 562.68 | 570.24 | 9 | same |
|  | GUDHI CubicalComplex (T) | native (Python 3.13.4) | 564.10 | 588.09 | 9 | same |

## Summary: Rust core (wasm) vs the fastest correct native library

| Case | Rust core, wasm (min ms) | Fastest native (min ms) | Ratio |
|---|---:|---:|---:|
| Rips, 200 points, complete, H0-H1 | 0.75 | GUDHI RipsPersistence 6.81 | 9.1x faster |
| Rips, 1000 points, t = 0.15, H0-H1 | 3.04 | GUDHI RipsPersistence 14.73 | 4.8x faster |
| Rips, 500-point sphere, t = 0.5, H0-H2 | 1.43 | GUDHI RipsPersistence 5.86 | 4.1x faster |
| Rips, 800-point circle, enclosing radius, H0-H1 | 150.63 | GUDHI RipsPersistence 2831.79 | 18.8x faster |
| Cubical 256x256 noise, T | 3.90 | GUDHI CubicalComplex 108.28 | 28x faster |
| Cubical 256x256 noise, V | 3.92 | CubicalRipser 36.09 | 9.2x faster |
| Cubical 1024x1024 smooth, T | 72.40 | GUDHI CubicalComplex 1652.45 | 23x faster |
| Cubical 1024x1024 smooth, V | 69.00 | CubicalRipser 512.49 | 7.4x faster |
| Cubical 64^3 noise, T | 235.40 | GUDHI CubicalComplex 1404.75 | 6.0x faster |
| Cubical 64^3 smooth, T | 33.96 | GUDHI CubicalComplex 564.10 | 16.6x faster |

## Notes

1. **CubicalRipser 0.0.34, `top_dim=True`**, the T-construction mode, returns
   wrong diagrams: on a 5x5 ring image it returns no pairs at all, and on
   random images it labels the H0 deaths as dimension 1 and omits the rest.
   It is listed for its timing only and is not counted as the fastest
   correct library. Its default mode is the V-construction and agrees with
   GUDHI's `CubicalComplex(vertices=...)` and with the Rust core's V rows;
   on a one-row image it also returns too few pairs, so the fixtures use
   GUDHI alone there.
2. **3D V rows** (CubicalRipser default, GUDHI `vertices=`) compute the
   V-construction, a different filtration from the T rows, so they carry no
   diagram check. The Rust core has no 3D V-construction.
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
   the remaining time (native total 117 ms, wasm 151 ms).
5. **The weakest case** is 3D noise: the H1 cohomology reduction has a long
   tail (measured on a 128^3 noise volume: 1% of the columns account for two
   thirds of the entries pushed from stored columns), and the wasm build is
   about 1.5x slower than the native build there (64^3 noise: 235 ms wasm,
   about 155 ms native; for comparison 1024x1024 T is 72 ms wasm, 53 ms
   native).
