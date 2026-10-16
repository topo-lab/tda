# The compute-heavy cases, Emscripten against wasm-bindgen, after the fixes (2026-10-16)

Apple M2 Ultra (24 cores), macOS, Node 24.4.0, one process, single thread.
Harness: `benchmarks/bindgen_switch/bench.mjs` and `startup.mjs`, unchanged.
Report: `research/rust-port-2026-10/21-bindgen-compute-gap.md` (TopoLab
workspace). The builds:

- **E**, the Emscripten module: `dist/` of `feat/bindgen-full-parity` at
  `4cf7842d` (1,351,223 bytes; its Rust engines are those of tag
  `archive/emscripten-2026-10-16`, `606f0415`; the module of
  `results-2026-10-16/`).
- **this branch**: `dist/` of `perf/bindgen-compute-gap` built on main
  `3eebd59f` (1,243,797 bytes). Rebased afterwards onto `8891edc8`
  (comment-only changes): the rebuilt module has the same code section;
  362 bytes of its data differ (line numbers in panic locations).
- **main**: `dist/` of main `3eebd59f` (1,250,348 bytes), which already
  holds the switch's copy fix and #66 (fewer instructions in the
  triangulation and the filtration order).

**Protocol.** Eight runs of `bench.mjs` (62 cases, 7 rounds each, rounds
alternating which build goes first, every output compared before timing:
all equal in every run): E against this branch and against main, each in
both argument orders (`bench-N`: E loaded first; `swapped-N`: the other
build first; the ratio of a swapped run is inverted so that every column is
other/E), twice. **Each run was opened by three consecutive one-minute
load averages below 6, sampled a minute apart, and kept only if every load
sample taken during it (before each round) stayed below 6**; three runs
were rejected and repeated (`load.log`: `bench-2` twice, maximum 9.0 and
21.8; `main-2` once, 9.4; their JSON is not kept). Load during the kept
runs: 2.12–3.34, 2.02–3.72, 2.73–4.39, 2.52–4.44 (this branch, runs 1 to
4); 2.95–4.81, 1.99–5.87, 2.06–4.02, 2.93–5.77 (main). Medians are the medians of
the per-run ratios; the times are the medians over the four runs of the
per-run medians.

## Every public function

| case | Emscripten | this branch | branch/E runs 1–4 | median | main/E runs 1–4 | median |
|---|---:|---:|---|---:|---|---:|
| version() | 0.09 µs | 0.01 µs | 0.126, 0.132, 0.120, 0.136 | 0.129 | 0.124, 0.134, 0.121, 0.129 | 0.126 |
| ripsComplex 30 points 2D, maxEdgeLength 0.5 | 7.50 µs | 6.82 µs | 0.899, 0.906, 0.931, 0.898 | 0.902 | 0.996, 1.013, 0.981, 0.978 | 0.989 |
| ripsComplex 1000 points 2D, maxEdgeLength 0.1 | 636.38 µs | 637.08 µs | 1.012, 0.973, 0.990, 1.019 | 1.001 | 1.000, 0.985, 0.995, 0.969 | 0.990 |
| ripsPersistence 30 points 2D, maxDim 1 | 19.14 µs | 18.45 µs | 0.966, 0.947, 0.971, 0.964 | 0.965 | 0.972, 0.955, 0.969, 0.963 | 0.966 |
| ripsPersistence 1000 points 2D, maxDim 1 | 19.66 ms | 19.75 ms | 0.996, 0.999, 1.003, 1.008 | 1.001 | 0.995, 0.998, 0.996, 0.988 | 0.996 |
| ripsPersistence 200 points 2D, representatives | 850.39 µs | 851.11 µs | 1.014, 0.978, 1.010, 0.992 | 1.001 | 0.976, 0.989, 0.977, 0.992 | 0.983 |
| cechComplex 12 points 4D | 106.62 µs | 105.84 µs | 0.981, 0.985, 0.990, 1.003 | 0.987 | 0.994, 1.005, 1.034, 1.017 | 1.011 |
| cechComplex 30 points 4D | 1.40 ms | 1.39 ms | 0.996, 1.014, 0.986, 0.980 | 0.991 | 0.996, 1.005, 0.991, 1.009 | 1.000 |
| cechPersistence 30 points 2D | 28.83 µs | 27.82 µs | 0.965, 0.975, 0.961, 0.964 | 0.965 | 0.983, 0.985, 0.981, 0.980 | 0.982 |
| cechPersistence 2000 points 2D | 2.87 ms | 2.76 ms | 0.951, 0.967, 0.968, 0.962 | 0.964 | 0.962, 0.958, 0.955, 0.940 | 0.956 |
| cechPersistence 2000 points 3D | 18.69 ms | 17.59 ms | 0.941, 0.939, 0.945, 0.935 | 0.940 | 0.935, 0.940, 0.956, 0.953 | 0.946 |
| delaunayCechComplex 20 points 3D | 57.50 µs | 53.85 µs | 0.934, 0.938, 0.939, 0.943 | 0.939 | 0.930, 0.929, 0.946, 0.937 | 0.933 |
| delaunayCechComplex 2000 points 3D | 16.72 ms | 15.67 ms | 0.925, 0.939, 0.940, 0.945 | 0.940 | 0.936, 0.937, 0.939, 0.945 | 0.938 |
| alphaComplex 20 points 3D | 50.76 µs | 46.89 µs | 0.929, 0.919, 0.928, 0.922 | 0.925 | 0.930, 0.940, 0.941, 0.956 | 0.940 |
| alphaComplex 10000 points 3D | 76.48 ms | 71.78 ms | 0.939, 0.941, 0.935, 0.943 | 0.940 | 0.944, 0.936, 0.939, 0.931 | 0.938 |
| alphaPersistence 20 points 3D | 57.53 µs | 54.49 µs | 0.924, 0.955, 0.969, 0.934 | 0.945 | 0.958, 0.953, 0.944, 0.967 | 0.956 |
| alphaPersistence 2000 points 3D | 16.77 ms | 15.88 ms | 0.942, 0.955, 0.942, 0.939 | 0.942 | 0.940, 0.941, 0.936, 0.937 | 0.939 |
| alphaPersistence 10000 points 3D | 88.99 ms | 84.24 ms | 0.964, 0.943, 0.946, 0.950 | 0.948 | 0.949, 0.937, 0.950, 0.947 | 0.948 |
| coupledAlphaComplex 20 points | 162.17 ms | 162.52 ms | 1.003, 0.998, 1.011, 1.000 | 1.001 | 1.002, 1.003, 0.997, 0.998 | 1.000 |
| witnessComplex 200 points, 20 landmarks | 139.96 µs | 134.54 µs | 0.946, 0.963, 0.959, 0.976 | 0.961 | 1.003, 1.008, 1.004, 1.027 | 1.006 |
| witnessComplex 2000 points, 100 landmarks | 2.23 ms | 2.17 ms | 0.997, 0.950, 0.973, 0.974 | 0.973 | 1.013, 1.003, 0.989, 1.021 | 1.008 |
| kFoldCoverComplex 20 points k 2 | 1.81 ms | 1.78 ms | 0.990, 0.984, 0.988, 0.973 | 0.986 | 1.000, 1.015, 1.003, 1.023 | 1.009 |
| kFoldCoverComplex 300 points k 2 | 51.19 ms | 49.92 ms | 0.974, 0.978, 0.978, 0.975 | 0.976 | 0.985, 1.009, 1.009, 1.007 | 1.008 |
| kFoldCoverPersistence 300 points k 3 | 179.45 ms | 175.84 ms | 0.982, 0.981, 0.982, 0.977 | 0.981 | 0.999, 1.012, 1.014, 1.005 | 1.009 |
| ellipsoids 60 points 2D | 43.12 µs | 36.63 µs | 0.860, 0.862, 0.848, 0.843 | 0.854 | 0.973, 0.979, 0.980, 0.980 | 0.980 |
| ellipsoids 2000 points 3D | 15.41 ms | 10.33 ms | 0.668, 0.665, 0.676, 0.670 | 0.669 | 1.022, 1.017, 1.022, 1.005 | 1.019 |
| ellipsoidRipsComplex 60 points 2D | 1.58 ms | 1.56 ms | 0.983, 0.984, 0.986, 0.990 | 0.985 | 1.009, 1.001, 1.014, 1.010 | 1.009 |
| ellipsoidRipsPersistence 400 points 2D | 1080.42 ms | 1077.43 ms | 1.001, 0.992, 0.998, 0.993 | 0.995 | 0.990, 1.002, 0.985, 1.014 | 0.996 |
| ellipsoidCechComplex 60 points 2D | 47.15 ms | 47.36 ms | 1.005, 1.005, 1.006, 1.003 | 1.005 | 1.008, 1.006, 1.004, 1.002 | 1.005 |
| ellipsoidCechPersistence 200 points 2D | 1931.56 ms | 1932.00 ms | 1.004, 0.996, 1.012, 0.997 | 1.000 | 1.001, 1.003, 1.004, 0.998 | 1.002 |
| wings 60 points | 26.79 µs | 25.67 µs | 0.955, 0.963, 0.958, 0.934 | 0.957 | 0.953, 0.955, 0.985, 0.954 | 0.954 |
| wingComplex 60 points | 13.81 ms | 13.70 ms | 0.988, 0.988, 0.997, 0.992 | 0.990 | 0.991, 0.988, 0.990, 0.981 | 0.989 |
| wingPersistence 400 points | 1124.10 ms | 1119.53 ms | 1.000, 0.979, 0.996, 0.998 | 0.997 | 0.993, 0.999, 0.981, 0.964 | 0.987 |
| boxFiltration 30 points 2D | 3.20 ms | 3.16 ms | 0.990, 0.986, 0.978, 0.986 | 0.986 | 0.975, 0.974, 0.988, 0.983 | 0.979 |
| boxFiltrationPersistence 200 points 2D | 288.53 ms | 286.02 ms | 0.997, 0.987, 0.996, 0.986 | 0.991 | 0.981, 0.985, 0.989, 0.980 | 0.983 |
| cubicalComplex 16x16 | 19.80 µs | 19.34 µs | 0.978, 0.974, 0.985, 0.970 | 0.976 | 0.992, 1.004, 1.012, 0.999 | 1.002 |
| cubicalComplex 256x256 | 4.88 ms | 4.87 ms | 1.002, 1.035, 1.005, 0.991 | 1.003 | 1.019, 1.027, 0.990, 1.009 | 1.014 |
| cubicalPersistence 16x16 | 18.83 µs | 17.86 µs | 0.959, 0.930, 0.953, 0.956 | 0.954 | 0.923, 0.941, 0.940, 0.944 | 0.941 |
| cubicalPersistence 256x256 | 3.80 ms | 3.79 ms | 0.998, 0.998, 1.014, 0.989 | 0.998 | 0.995, 1.007, 1.007, 1.004 | 1.006 |
| cubicalPersistence 32^3 | 18.28 ms | 18.17 ms | 0.995, 0.979, 0.998, 0.990 | 0.993 | 0.990, 0.998, 0.989, 1.006 | 0.994 |
| cubicalPersistence 8^4 | 5.56 ms | 5.55 ms | 1.008, 1.008, 0.985, 0.993 | 1.001 | 1.000, 1.000, 0.998, 1.016 | 1.000 |
| persistence of a 30-point Rips complex | 13.68 µs | 12.67 µs | 0.921, 0.922, 0.930, 0.927 | 0.925 | 0.937, 0.937, 0.929, 0.922 | 0.933 |
| persistence of a 1000-point Rips complex | 1.37 ms | 1.34 ms | 0.988, 0.974, 0.977, 0.994 | 0.983 | 1.006, 0.999, 0.997, 1.015 | 1.002 |
| prepareComplex + persistence + dispose, 30-point Rips | 16.16 µs | 14.65 µs | 0.913, 0.913, 0.903, 0.874 | 0.908 | 0.915, 0.906, 0.922, 0.907 | 0.911 |
| zigzagPersistence 30 vertices | 13.86 µs | 13.53 µs | 1.003, 0.971, 0.987, 0.944 | 0.979 | 1.008, 0.981, 1.010, 1.019 | 1.009 |
| zigzagPersistence 3000 vertices | 987.12 µs | 985.38 µs | 1.004, 1.001, 1.000, 0.997 | 1.000 | 0.995, 1.014, 0.981, 1.032 | 1.004 |
| volumeOptimalCycles alpha 20 points 3D | 30.53 µs | 29.63 µs | 0.982, 0.981, 0.953, 0.960 | 0.971 | 0.904, 0.935, 0.956, 0.966 | 0.945 |
| volumeOptimalCycles alpha 300 points 3D | 920.27 µs | 919.03 µs | 0.974, 0.967, 1.002, 1.031 | 0.988 | 0.991, 0.970, 0.979, 0.984 | 0.982 |
| bettiNumbers small diagram | 1.28 µs | 0.92 µs | 0.726, 0.732, 0.728, 0.672 | 0.727 | 0.703, 0.716, 0.727, 0.716 | 0.716 |
| bettiCurve 1000-point diagram, 64 points | 18.43 µs | 17.57 µs | 0.961, 0.969, 0.962, 0.894 | 0.962 | 0.996, 0.986, 0.977, 0.941 | 0.982 |
| persistenceLandscape 10 pairs | 1.78 µs | 1.11 µs | 0.610, 0.633, 0.629, 0.609 | 0.619 | 0.637, 0.622, 0.649, 0.626 | 0.631 |
| persistenceLandscape 1000 pairs, 3 layers | 81.54 µs | 81.89 µs | 1.037, 0.957, 0.985, 1.006 | 0.996 | 0.961, 0.979, 0.995, 0.993 | 0.986 |
| persistenceImage 10 pairs, 20x20 | 16.55 µs | 15.27 µs | 0.916, 0.928, 0.913, 0.937 | 0.922 | 1.010, 0.997, 1.003, 0.982 | 1.000 |
| persistenceImage 1000 pairs, 100x100 | 34.83 ms | 33.26 ms | 0.953, 0.952, 0.961, 0.955 | 0.954 | 1.040, 1.047, 1.039, 1.039 | 1.039 |
| diagramBottleneck 10 points a side | 5.68 µs | 5.02 µs | 0.888, 0.875, 0.890, 0.892 | 0.889 | 0.890, 0.894, 0.895, 0.887 | 0.892 |
| diagramBottleneck 1000 points a side | 16.26 ms | 16.17 ms | 0.998, 0.995, 0.995, 0.989 | 0.995 | 0.992, 0.990, 0.994, 0.990 | 0.991 |
| diagramWasserstein 10 points a side, order 2 | 4.97 µs | 4.41 µs | 0.873, 0.893, 0.894, 0.880 | 0.887 | 0.875, 0.868, 0.879, 0.876 | 0.875 |
| diagramWasserstein 1000 points a side, order 1.5 | 33.60 ms | 33.47 ms | 0.989, 0.994, 1.008, 0.995 | 0.994 | 0.998, 0.992, 0.993, 0.990 | 0.992 |
| mapper 200 points | 58.20 µs | 57.09 µs | 0.976, 0.972, 0.989, 0.984 | 0.980 | 0.996, 0.992, 0.994, 1.004 | 0.995 |
| mapper 2000 points | 1.17 ms | 1.18 ms | 1.004, 1.015, 0.990, 1.023 | 1.009 | 1.002, 1.003, 1.015, 0.985 | 1.002 |
| a refused call (ripsPersistence, maxDim -1) | 3.37 µs | 3.33 µs | 0.980, 0.997, 1.006, 0.992 | 0.995 | 1.027, 0.995, 1.002, 1.006 | 1.004 |
| a refused call in the engine (persistence, field 4) | 2.95 µs | 2.93 µs | 0.958, 1.011, 1.003, 1.002 | 1.002 | 0.983, 1.004, 0.993, 0.992 | 0.992 |

The eight cases that were slower on the wasm-bindgen module at the switch
(`results-2026-10-16/`: 1.011 to 1.043 in both runs) are all below 1 on this
branch: `persistenceImage` 1,000 pairs 0.954 (main 1.039),
`ellipsoidRipsComplex` 0.985 (main 1.009), `kFoldCoverComplex` 300 points
0.976 (main 1.008), `kFoldCoverPersistence` 0.981 (main 1.009),
`alphaPersistence` 20 points 0.945 (main 0.956: #66 closed this one),
`ellipsoids` 2,000 points 0.669 (main 1.019), `cechComplex` 12 points in 4D
0.987 (main 1.011), `ripsComplex` 30 points 0.902 (main 0.989).

Medians above 1 on this branch, all within 1%: `ellipsoidCechComplex` 60
points 1.005 (1.003 to 1.006 in the four runs; main 1.005: not touched
here), `mapper` 2,000 points 1.009 (0.990 to 1.023; main 1.002),
`cubicalComplex` 256x256 1.003 (0.991 to 1.035), and 1.000 to 1.002 for
`ripsComplex` 1,000 points, `ripsPersistence` 1,000 points and with
representatives, `coupledAlphaComplex`, `cubicalPersistence` 8^4,
`zigzagPersistence` 3,000 vertices and the refused call in the engine; each
of these has runs on both sides of 1.

## Startup (`startup.json`, 20 fresh processes each, E against this branch)

| ms, median (min) | Emscripten | this branch | branch/E |
|---|---:|---:|---:|
| import | 5.46 (4.92) | 4.67 (3.96) | 0.85 |
| compile | 1.82 (1.76) | 1.69 (1.61) | 0.93 |
| instantiate | 5.05 (4.54) | 0.68 (0.62) | 0.14 |
| firstCall | 1.91 (1.81) | 1.58 (1.47) | 0.83 |
| loadDefault | 7.70 (7.22) | 3.32 (3.21) | 0.43 |
| firstCallAfterDefault | 1.91 (1.78) | 1.60 (1.51) | 0.84 |

Load 4.57 to 4.85.
