# Rust core: same-input timings against GUDHI, ripser.py and CubicalRipser

Measured 2026-10-04 on an Apple M2 Ultra (16 performance cores), macOS
26.6.2, with other work running (load average about 10 throughout; every
benchmark is single-threaded). wasm side: Node v24.4.0 (V8), the Rust core
built by `scripts/build_rust.sh` (Rust 1.98.1, wasm-bindgen 0.2.128,
`+simd128`, wasm-opt 132 `-O3`, 207,676-byte `.wasm`) and the engine's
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
| Rips, 200 random 2D points, threshold 2.0 (complete), H0-H1 | **Rust core (wasm)** | wasm (Node v24.4.0) | 0.74 | 0.78 | 9 | same |
|  | GUDHI RipsPersistence | native (Python 3.13.4) | 6.19 | 7.30 | 9 | same |
|  | ripser.py | native (Python 3.13.4) | 7.48 | 8.54 | 9 | same |
|  | engine: vendored Ripser (wasm, float32) | wasm (Node v24.4.0) | 9.43 | 9.49 | 9 | same |
|  | GUDHI RipsComplex + simplex tree | native (Python 3.13.4) | 625.33 | 640.99 | 9 | same |
|  | engine: GUDHI Rips + persistence (wasm) | wasm (Node v24.4.0) | 4658.25 | 4748.82 | 2 | same |
| Rips, 1000 random 2D points, threshold 0.15, H0-H1 | **Rust core (wasm)** | wasm (Node v24.4.0) | 3.07 | 3.20 | 9 | same |
|  | GUDHI RipsPersistence | native (Python 3.13.4) | 14.86 | 16.71 | 9 | same |
|  | engine: vendored Ripser (wasm, float32) | wasm (Node v24.4.0) | 22.47 | 24.34 | 9 | same |
|  | ripser.py | native (Python 3.13.4) | 24.26 | 30.44 | 9 | same |
|  | GUDHI RipsComplex + simplex tree | native (Python 3.13.4) | 193.97 | 208.04 | 9 | same |
|  | engine: GUDHI Rips + persistence (wasm) | wasm (Node v24.4.0) | 1382.59 | 1419.09 | 3 | same |
| Rips, 500-point noisy sphere, threshold 0.5, H0-H2 | **Rust core (wasm)** | wasm (Node v24.4.0) | 1.40 | 1.51 | 9 | same |
|  | GUDHI RipsPersistence | native (Python 3.13.4) | 6.05 | 6.34 | 9 | same |
|  | ripser.py | native (Python 3.13.4) | 22.63 | 24.93 | 9 | same |
|  | engine: vendored Ripser (wasm, float32) | wasm (Node v24.4.0) | 30.66 | 31.13 | 9 | same |
|  | GUDHI RipsComplex + simplex tree | native (Python 3.13.4) | 87.63 | 95.06 | 9 | same |
|  | engine: GUDHI Rips + persistence (wasm) | wasm (Node v24.4.0) | 642.02 | 656.89 | 9 | same |
| Rips, 800-point noisy circle, no threshold (enclosing radius), H0-H1 | **Rust core (wasm)** | wasm (Node v24.4.0) | 165.05 | 169.60 | 9 | same |
|  | GUDHI RipsPersistence | native (Python 3.13.4) | 2546.49 | 2548.94 | 3 | same |
|  | ripser.py | native (Python 3.13.4) | 2690.91 | 2739.96 | 3 | same |
|  | engine: vendored Ripser (wasm, float32) | wasm (Node v24.4.0) | 3585.22 | 3598.33 | 3 | same |
| Cubical 2D, 256x256 uniform noise | **Rust core V (wasm)** | wasm (Node v24.4.0) | 3.85 | 4.09 | 9 | same |
|  | **Rust core T (wasm)** | wasm (Node v24.4.0) | 3.96 | 4.08 | 9 | same |
|  | engine: C++ union-find V (wasm) | wasm (Node v24.4.0) | 17.58 | 18.11 | 9 | same |
|  | CubicalRipser (top_dim=True; wrong output in 0.0.34) | native (Python 3.13.4) | 19.77 | 21.64 | 9 | wrong diagram (see note) |
|  | CubicalRipser (V) | native (Python 3.13.4) | 35.04 | 37.28 | 9 | same |
|  | engine: GUDHI cubical T (wasm) | wasm (Node v24.4.0) | 73.17 | 78.82 | 9 | same |
|  | GUDHI CubicalComplex (V) | native (Python 3.13.4) | 81.83 | 89.27 | 9 | same |
|  | GUDHI CubicalComplex (T) | native (Python 3.13.4) | 99.66 | 109.01 | 9 | same |
| Cubical 2D, 1024x1024 smooth field | **Rust core V (wasm)** | wasm (Node v24.4.0) | 68.09 | 77.90 | 9 | same |
|  | **Rust core T (wasm)** | wasm (Node v24.4.0) | 69.79 | 73.99 | 9 | same |
|  | CubicalRipser (top_dim=True; wrong output in 0.0.34) | native (Python 3.13.4) | 309.38 | 314.77 | 9 | wrong diagram (see note) |
|  | engine: C++ union-find V (wasm) | wasm (Node v24.4.0) | 310.59 | 316.44 | 9 | same |
|  | CubicalRipser (V) | native (Python 3.13.4) | 502.64 | 514.75 | 9 | same |
|  | engine: GUDHI cubical T (wasm) | wasm (Node v24.4.0) | 1311.27 | 1324.37 | 3 | same |
|  | GUDHI CubicalComplex (V) | native (Python 3.13.4) | 1321.91 | 1429.10 | 3 | same |
|  | GUDHI CubicalComplex (T) | native (Python 3.13.4) | 1618.81 | 1724.06 | 3 | same |
| Cubical 3D, 64^3 uniform noise | CubicalRipser (top_dim=True; wrong output in 0.0.34) | native (Python 3.13.4) | 131.72 | 135.35 | 9 | wrong diagram (see note) |
|  | **Rust core T (wasm)** | wasm (Node v24.4.0) | 241.75 | 249.17 | 9 | same |
|  | CubicalRipser (V) | native (Python 3.13.4) | 546.23 | 559.19 | 9 |  |
|  | GUDHI CubicalComplex (V) | native (Python 3.13.4) | 1108.66 | 1138.95 | 3 |  |
|  | engine: GUDHI cubical T (wasm) | wasm (Node v24.4.0) | 1233.03 | 1259.04 | 3 | same |
|  | GUDHI CubicalComplex (T) | native (Python 3.13.4) | 1369.21 | 1394.35 | 3 | same |
| Cubical 3D, 64^3 smooth field | **Rust core T (wasm)** | wasm (Node v24.4.0) | 34.82 | 36.06 | 9 | same |
|  | CubicalRipser (V) | native (Python 3.13.4) | 77.91 | 80.36 | 9 |  |
|  | CubicalRipser (top_dim=True; wrong output in 0.0.34) | native (Python 3.13.4) | 108.75 | 116.59 | 9 | wrong diagram (see note) |
|  | GUDHI CubicalComplex (V) | native (Python 3.13.4) | 409.17 | 463.46 | 9 |  |
|  | engine: GUDHI cubical T (wasm) | wasm (Node v24.4.0) | 535.75 | 558.44 | 9 | same |
|  | GUDHI CubicalComplex (T) | native (Python 3.13.4) | 570.29 | 594.08 | 9 | same |

## Summary: Rust core (wasm) vs the fastest correct native library

| Case | Rust core, wasm (min ms) | Fastest native (min ms) | Ratio |
|---|---:|---:|---:|
| Rips, 200 points, complete, H0-H1 | 0.74 | GUDHI RipsPersistence 6.19 | 8.4x faster |
| Rips, 1000 points, t = 0.15, H0-H1 | 3.07 | GUDHI RipsPersistence 14.86 | 4.8x faster |
| Rips, 500-point sphere, t = 0.5, H0-H2 | 1.40 | GUDHI RipsPersistence 6.05 | 4.3x faster |
| Rips, 800-point circle, enclosing radius, H0-H1 | 165.05 | GUDHI RipsPersistence 2546.49 | 15.4x faster |
| Cubical 256x256 noise, T | 3.96 | GUDHI CubicalComplex 99.66 | 25x faster |
| Cubical 256x256 noise, V | 3.85 | CubicalRipser 35.04 | 9.1x faster |
| Cubical 1024x1024 smooth, T | 69.79 | GUDHI CubicalComplex 1618.81 | 23x faster |
| Cubical 1024x1024 smooth, V | 68.09 | CubicalRipser 502.64 | 7.4x faster |
| Cubical 64^3 noise, T | 241.75 | GUDHI CubicalComplex 1369.21 | 5.7x faster |
| Cubical 64^3 smooth, T | 34.82 | GUDHI CubicalComplex 570.29 | 16x faster |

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
   the remaining time (native total 117 ms, wasm 165 ms).
5. **The weakest case** is 3D noise: the H1 cohomology reduction has a long
   tail (measured on a 128^3 noise volume: 1% of the columns account for two
   thirds of the entries pushed from stored columns), and the wasm build is
   about 1.6x slower than the native build there (64^3 noise: 242 ms wasm,
   154 ms native; for comparison 1024x1024 T is 70 ms wasm, 53 ms native).
