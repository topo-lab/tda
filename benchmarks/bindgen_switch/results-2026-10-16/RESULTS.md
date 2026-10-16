# The Emscripten module against the wasm-bindgen module (2026-10-16)

Apple M2 Ultra (24 cores), macOS, Node 24.4.0, one process, single
thread. The two builds:

- **Emscripten** (E): `dist/` of `feat/bindgen-full-parity`, the last
  Emscripten build (C++ glue at `2d9c0d03`, unchanged up to `6eab9033`;
  `dist/tda.wasm` 1,351,223 bytes).
- **wasm-bindgen** (B): `dist/` of `feat/switch-to-bindgen` at `51763156`
  (`dist/tda.wasm` 1,253,156 bytes; `f7e236fd` changes only a comment).

Same Rust engines (`rust/tda-core`, `ot-diagram`, `musl-math`) in both;
what differs is the toolchain (wasm32-unknown-emscripten + emcc + Embind
against wasm32-unknown-unknown + wasm-bindgen), the allocator, the memory
layout and the glue.

**Quiet machine (rule 6).** Each run started after three consecutive
one-minute load averages below 6, sampled a minute apart
(`load-run1.log`: 4.93, 4.63, 4.32 from 10:30 to 10:32; `load-run2.log`:
4.95, 4.31, 4.80 from 10:47 to 10:49). Load during the runs (sampled
before each round): run 1 4.08–5.16, run 2 4.25–5.72, startup 4.30–4.32.

**Protocol.** `bench.mjs`: every output of the two builds compared first
(62 cases: keys, typed-array types, every element by `Object.is`; all
equal), then 7 rounds alternating which build goes first; per round and
case, warm-up calls (a tenth of `reps`) then `reps` calls timed together;
the median over rounds of the time per call. Run 2 (`bench-swapped.json`)
is the same with the builds' argument order swapped (B loaded first), to
expose load-order and JIT effects. `startup.mjs`: 20 fresh processes per
build, alternating.

## Startup (`startup.json`, N = 20 each)

| ms, median (min) | Emscripten | wasm-bindgen | B/E |
|---|---:|---:|---:|
| import | 5.32 (4.86) | 4.41 (3.89) | 0.83 |
| compile | 1.84 (1.77) | 1.68 (1.60) | 0.92 |
| instantiate | 4.94 (4.43) | 0.68 (0.61) | 0.14 |
| firstCall | 1.88 (1.74) | 1.60 (1.49) | 0.85 |
| loadDefault | 7.60 (7.15) | 3.42 (3.06) | 0.45 |
| firstCallAfterDefault | 1.89 (1.75) | 1.61 (1.50) | 0.85 |

`import`: the package's `index.js`; `compile`: `WebAssembly.compile` of the
bytes; `instantiate`: `load(module)`; `loadDefault`: `load()` reading
`tda.wasm` from disk; `firstCall`: `ripsPersistence` of 10 points.

## Every public function (`bench.json`, `bench-swapped.json`)

| case | reps | Emscripten | wasm-bindgen | B/E run 1 | B/E run 2 |
|---|---:|---:|---:|---:|---:|
| version() | 20000 | 0.09 µs | 0.01 µs | 0.121 | 0.133 |
| ripsComplex 30 points 2D, maxEdgeLength 0.5 | 2000 | 7.44 µs | 7.58 µs | 1.018 | 1.011 |
| ripsComplex 1000 points 2D, maxEdgeLength 0.1 | 20 | 655.91 µs | 648.90 µs | 0.989 | 0.976 |
| ripsPersistence 30 points 2D, maxDim 1 | 2000 | 19.48 µs | 18.75 µs | 0.963 | 0.973 |
| ripsPersistence 1000 points 2D, maxDim 1 | 3 | 20.33 ms | 20.30 ms | 0.999 | 0.985 |
| ripsPersistence 200 points 2D, representatives | 20 | 843.42 µs | 855.05 µs | 1.014 | 0.993 |
| cechComplex 12 points 4D | 200 | 109.17 µs | 111.71 µs | 1.023 | 1.014 |
| cechComplex 30 points 4D | 20 | 1.44 ms | 1.43 ms | 0.992 | 0.997 |
| cechPersistence 30 points 2D | 1000 | 29.22 µs | 29.41 µs | 1.006 | 0.994 |
| cechPersistence 2000 points 2D | 10 | 2.93 ms | 2.93 ms | 0.999 | 0.986 |
| cechPersistence 2000 points 3D | 3 | 19.27 ms | 19.06 ms | 0.989 | 0.989 |
| delaunayCechComplex 20 points 3D | 500 | 58.89 µs | 57.94 µs | 0.984 | 0.981 |
| delaunayCechComplex 2000 points 3D | 3 | 17.17 ms | 17.15 ms | 0.999 | 0.979 |
| alphaComplex 20 points 3D | 500 | 51.04 µs | 51.49 µs | 1.009 | 1.024 |
| alphaComplex 10000 points 3D | 3 | 80.43 ms | 80.00 ms | 0.995 | 0.994 |
| alphaPersistence 20 points 3D | 500 | 57.43 µs | 58.37 µs | 1.016 | 1.016 |
| alphaPersistence 2000 points 3D | 5 | 17.14 ms | 17.35 ms | 1.012 | 1.007 |
| alphaPersistence 10000 points 3D | 3 | 95.23 ms | 94.60 ms | 0.993 | 0.982 |
| coupledAlphaComplex 20 points | 50 | 165.66 ms | 165.71 ms | 1.000 | 0.999 |
| witnessComplex 200 points, 20 landmarks | 100 | 147.66 µs | 145.39 µs | 0.985 | 1.008 |
| witnessComplex 2000 points, 100 landmarks | 5 | 2.29 ms | 2.27 ms | 0.995 | 1.007 |
| kFoldCoverComplex 20 points k 2 | 50 | 1.86 ms | 1.90 ms | 1.022 | 1.004 |
| kFoldCoverComplex 300 points k 2 | 3 | 52.66 ms | 53.78 ms | 1.021 | 1.012 |
| kFoldCoverPersistence 300 points k 3 | 3 | 185.55 ms | 189.68 ms | 1.022 | 1.013 |
| ellipsoids 60 points 2D | 500 | 43.71 µs | 43.56 µs | 0.997 | 0.994 |
| ellipsoids 2000 points 3D | 5 | 15.66 ms | 15.86 ms | 1.013 | 1.025 |
| ellipsoidRipsComplex 60 points 2D | 100 | 1.64 ms | 1.67 ms | 1.023 | 1.022 |
| ellipsoidRipsPersistence 400 points 2D | 3 | 1095.67 ms | 1086.03 ms | 0.991 | 1.021 |
| ellipsoidCechComplex 60 points 2D | 20 | 48.20 ms | 48.20 ms | 1.000 | 0.997 |
| ellipsoidCechPersistence 200 points 2D | 3 | 1969.30 ms | 1983.39 ms | 1.007 | 1.006 |
| wings 60 points | 500 | 26.82 µs | 25.54 µs | 0.952 | 0.969 |
| wingComplex 60 points | 100 | 14.07 ms | 14.13 ms | 1.005 | 1.017 |
| wingPersistence 400 points | 3 | 1117.81 ms | 1142.58 ms | 1.022 | 0.992 |
| boxFiltration 30 points 2D | 50 | 3.22 ms | 3.21 ms | 0.997 | 0.967 |
| boxFiltrationPersistence 200 points 2D | 3 | 294.01 ms | 286.76 ms | 0.975 | 0.993 |
| cubicalComplex 16x16 | 2000 | 20.06 µs | 20.28 µs | 1.011 | 0.988 |
| cubicalComplex 256x256 | 10 | 5.02 ms | 5.08 ms | 1.012 | 0.995 |
| cubicalPersistence 16x16 | 2000 | 19.00 µs | 17.76 µs | 0.935 | 0.947 |
| cubicalPersistence 256x256 | 10 | 3.88 ms | 3.86 ms | 0.995 | 1.001 |
| cubicalPersistence 32^3 | 10 | 18.20 ms | 18.22 ms | 1.001 | 0.969 |
| cubicalPersistence 8^4 | 10 | 5.62 ms | 5.61 ms | 0.998 | 1.017 |
| persistence of a 30-point Rips complex | 1000 | 13.99 µs | 13.09 µs | 0.936 | 0.945 |
| persistence of a 1000-point Rips complex | 10 | 1.37 ms | 1.38 ms | 1.008 | 1.030 |
| prepareComplex + persistence + dispose, 30-point Rips | 1000 | 15.99 µs | 14.56 µs | 0.911 | 0.866 |
| zigzagPersistence 30 vertices | 1000 | 13.80 µs | 14.00 µs | 1.014 | 1.009 |
| zigzagPersistence 3000 vertices | 10 | 1.00 ms | 1.01 ms | 1.006 | 0.994 |
| volumeOptimalCycles alpha 20 points 3D | 100 | 31.18 µs | 30.96 µs | 0.993 | 0.970 |
| volumeOptimalCycles alpha 300 points 3D | 3 | 927.97 µs | 911.35 µs | 0.982 | 0.984 |
| bettiNumbers small diagram | 20000 | 1.29 µs | 0.91 µs | 0.704 | 0.708 |
| bettiCurve 1000-point diagram, 64 points | 1000 | 18.75 µs | 17.41 µs | 0.929 | 1.026 |
| persistenceLandscape 10 pairs | 5000 | 1.80 µs | 1.13 µs | 0.625 | 0.661 |
| persistenceLandscape 1000 pairs, 3 layers | 50 | 84.16 µs | 84.21 µs | 1.001 | 0.958 |
| persistenceImage 10 pairs, 20x20 | 1000 | 16.83 µs | 16.64 µs | 0.989 | 1.003 |
| persistenceImage 1000 pairs, 100x100 | 3 | 35.45 ms | 36.67 ms | 1.035 | 1.043 |
| diagramBottleneck 10 points a side | 5000 | 5.79 µs | 5.13 µs | 0.886 | 0.904 |
| diagramBottleneck 1000 points a side | 10 | 16.62 ms | 16.36 ms | 0.985 | 1.001 |
| diagramWasserstein 10 points a side, order 2 | 5000 | 5.06 µs | 4.45 µs | 0.878 | 0.873 |
| diagramWasserstein 1000 points a side, order 1.5 | 3 | 33.88 ms | 34.17 ms | 1.008 | 0.985 |
| mapper 200 points | 200 | 59.51 µs | 60.93 µs | 1.024 | 1.006 |
| mapper 2000 points | 10 | 1.21 ms | 1.30 ms | 1.073 | 1.008 |
| a refused call (ripsPersistence, maxDim -1) | 20000 | 3.36 µs | 3.41 µs | 1.015 | 1.003 |
| a refused call in the engine (persistence, field 4) | 5000 | 3.02 µs | 3.01 µs | 0.998 | 1.005 |

B/E above 1 means the wasm-bindgen module took longer.

## version()

Before the fix (`version-uncached.json`, the wasm-bindgen module of
`feat/bindgen-full-parity`, decoding the string on every call): 0.108 µs
(E) against 0.173 µs (B), B/E 1.61. After it (`51763156`, the string read
once at load): 0.091 against 0.011, B/E 0.12.

## Reading

- **Binding layer:** equal or faster where it is a visible part of the
  call (both runs): refused calls 0.998–1.015, small persistence and
  cubical calls 0.935–0.947 (`cubicalComplex` 16×16 1.011 and 0.988),
  `prepareComplex` round trip 0.866–0.911, landscape and Betti numbers on
  small diagrams 0.625–0.708, distances on 10 points a side 0.873–0.904.
  Copies alone (`longPairsFlat` on 200,000 pairs through the raw binding,
  4.8 MB in and out; in the second quiet window): 0.979 and 0.895 (the
  same call returning nothing).
- **Startup:** instantiation 0.68 against 4.94 ms; `load()` from disk 3.42
  against 7.60 ms.
- **Slower in both runs by more than 1%:** `persistenceImage` 1,000 pairs
  at 100×100 (1.035, 1.043), `ellipsoidRipsComplex` 60 points (1.023,
  1.022), `kFoldCoverComplex` 300 points (1.021, 1.012),
  `kFoldCoverPersistence` 300 points (1.022, 1.013), `alphaPersistence` 20
  points (1.016, 1.016), `ellipsoids` 2,000 points (1.013, 1.025),
  `cechComplex` 12 points in 4D (1.023, 1.014), `ripsComplex` 30 points
  (1.018, 1.011). `mapper` 2,000 points read 1.073 in run 1 and 1.008 in
  run 2 (the raw binding 0.979 and 0.994): an order effect, not a
  difference. These are defects to explain, not noise to ignore; what is
  known about them is in research/rust-port-2026-10/19-switch-to-bindgen.md
  §3 of the TopoLab workspace: the binding layer is not the cause (the
  difference grows with the computation, not with the input and output),
  wasm-opt's version and flags are not the cause, and for
  `persistenceImage` most of the gap is the memory layout (data after the
  stack).
