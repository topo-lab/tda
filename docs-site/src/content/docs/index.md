---
title: Overview
description: What topolab TDA computes, where it runs, how stable each part is, and its licence.
---

## What it computes

topolab TDA is topological data analysis in Rust. It builds a filtered complex from points or from an image, computes its persistent homology, and compares or summarises the diagrams. One Rust engine ships as three packages:

| Package | Install | For | Start |
|---|---|---|---|
| npm `@topolab/tda` 0.4.1 | `npm install @topolab/tda` | the browser and Node.js 22 or later: the engine compiled to WebAssembly, no runtime dependency, nothing native to install | [Getting started](/getting-started/?lang=typescript), [API reference](/api/?lang=typescript) |
| PyPI `topolab-tda` 0.1.1 | `pip install topolab-tda` | CPython 3.10 or later, with NumPy arrays in and out | [Getting started](/getting-started/?lang=python), [API reference](/api/?lang=python) |
| crates.io `topolab-tda` 0.1.1 | `cargo add topolab-tda` | Rust 1.85 or later | [Getting started](/getting-started/?lang=rust), [API reference](/api/?lang=rust), [the crate on docs.rs](https://docs.rs/topolab-tda) |

The npm and Python packages have the same functions, options and results (in Python, the names in snake_case); the Rust crate is the engine both call, with the functions listed in the [API reference](/api/#npm-python-and-rust). Choose a package at the top of the page to see its examples and API reference. **WebAssembly** opens the JavaScript and TypeScript API for the npm package. Everything runs on the caller's machine. The table below names the npm functions.

| Feature | Functions | Status | Guide |
|---|---|---|---|
| Alpha complex, unweighted or weighted (points in 3D) | `alphaComplex`, `alphaPersistence` | Stable | [Alpha complex](/guides/alpha-complex/) |
| Rips complex, persistence and representatives | `ripsComplex`, `ripsPersistence` | Experimental | [Rips complex](/guides/rips-complex/) |
| Čech and Delaunay–Čech complexes | `cechComplex`, `cechPersistence`, `delaunayCechComplex` | Stable | [Čech and witness](/guides/cech-and-witness/) |
| Euclidean (weak) witness complex | `witnessComplex` | Experimental | [Čech and witness](/guides/cech-and-witness/) |
| Cubical complexes of images and volumes, T- and V-constructions | `cubicalComplex`, `cubicalPersistence` | Stable (V-construction experimental) | [Cubical complexes](/guides/cubical-complexes/) |
| Ellipsoid complex (Rips-type, a flag complex) | `ellipsoids`, `ellipsoidRipsComplex`, `ellipsoidRipsPersistence` | Experimental | [Ellipsoid complexes](/guides/ellipsoid-complexes/) |
| Ellipsoidal Čech complex (a nerve) | `ellipsoidCechComplex`, `ellipsoidCechPersistence` | Experimental | [Ellipsoid complexes](/guides/ellipsoid-complexes/) |
| Wing complex (2D, a flag complex) | `wings`, `wingComplex`, `wingPersistence` | Experimental | [Wing complex](/guides/wing-complex/) |
| Box filtration (2D and 3D) | `boxFiltration`, `boxFiltrationPersistence` | Experimental | [Box filtration](/guides/box-filtration/) |
| k-fold cover complex (multicover, fixed k) | `kFoldCoverComplex`, `kFoldCoverPersistence` | Stable | [k-fold cover](/guides/k-fold-cover/) |
| Coupled alpha complex (2D) | `coupledAlphaComplex` | Experimental | [Coupled alpha (2D)](/guides/coupled-alpha/) |
| Persistent homology of any explicit complex | `persistence` | Stable | [Filtrations and scales](/concepts/filtrations-and-scales/) |
| Zigzag persistence | `zigzagPersistence`, `insertOp`, `removeOp` | Stable | [Zigzag persistence](/guides/zigzag-persistence/) |
| Vineyards: the classes of a diagram followed through a homotopy of the values, of images and of moving point clouds | `vineyard`, `cubicalVineyard`, `ripsVineyard` | Stable | [Vineyards](/guides/vineyards/) |
| Two-parameter persistence: minimal presentations, bigraded Betti numbers, Hilbert function, barcodes along lines, the augmented arrangement, coarsening, RIVET's input files | `functionRipsPresentation`, `degreeRipsPresentation`, `bifiltrationPresentation`, `firepPresentation`, `bigradedBetti`, `fiberedBarcode`, `coarsenPresentation`, `parseRivetInput`, `rivetPresentation`, `augmentedArrangement` (`@topolab/tda/experimental`) | Experimental | [Two-parameter persistence](/guides/two-parameter-persistence/) |
| Commutative ladders CL(n): decomposition for n ≤ 4, interval approximation for any n | `@topolab/tda/ladder` | Experimental | [Commutative ladders](/guides/commutative-ladders/) |
| Bottleneck and Wasserstein distances, exact, with the matching | `diagramBottleneck`, `diagramWasserstein` | Stable | [Diagram distances](/guides/diagram-distances/) |
| Betti numbers and curves, persistence landscapes, persistence images | `bettiNumbers`, `bettiCurve`, `persistenceLandscape`, `persistenceImage` | Experimental | [Vectorizations](/guides/vectorizations/) |
| Volume-optimal cycles ((n−1)-homology in Rⁿ) | `volumeOptimalCycles` | Experimental | [Volume-optimal cycles](/guides/volume-optimal-cycles/) |
| Prepared complexes | `prepareComplex` (`@topolab/tda/experimental`) | Experimental | [Prepared complexes](/guides/prepared-complexes/) |

Persistence takes coefficients in Z/p for every prime p up to 2^31 − 1 (default 2); zigzag persistence and two-parameter persistence are over Z/2.

## Entry points

| Import | What it holds |
|---|---|
| `@topolab/tda` | Loading (`load`, `unload`, `isLoaded`, `version`), every complex builder, persistence, zigzag, vineyards, two-parameter persistence, volume-optimal cycles, diagram functions, `pointCloud`, `materialize`, `flatten` |
| `@topolab/tda/ladder` | Commutative ladders, a WebAssembly module of its own with its own `load`, `unload`, `isLoaded` and `version`; experimental as a whole |
| `@topolab/tda/experimental` | APIs that may change or go away in any release and that leave the plain-data contract of the root: `prepareComplex` and `augmentedArrangement` |
| `@topolab/tda/tda.wasm` | The main WebAssembly binary, for `load(source)` |
| `@topolab/tda/ladder.wasm` | The ladder binary, for the ladder module's `load(source)` |
| `@topolab/tda/package.json` | The package metadata |

No other file of the package's `dist/` is exported. `tda.wasm` is about 2.1 MB (about 0.8 MB gzipped); `ladder.wasm` is about 0.19 MB. Both are built with Rust 1.98.1, wasm-bindgen 0.2.129 and Binaryen 132 in release mode.

## Platforms

The npm package's; the Python package's wheels and tested versions are on [Getting started](/getting-started/?lang=python#install).

| | Needs | Tested |
|---|---|---|
| Node.js | 22 or later | 22 and 24 |
| Browsers | WebAssembly SIMD, bulk memory and reference types: Chrome 96, Firefox 89, Safari 16.4 or later by the feature list | current Chrome, Edge, Firefox and WebKit (Playwright), macOS Safari and Safari in the iOS 27.1 Simulator, direct and bundled by Vite, esbuild and webpack |
| Operating systems | none beyond the above | macOS (arm64) and a Linux container; **not** Windows, native Linux x86-64, Android or a physical iPhone or iPad |

The minimum browser versions come from the WebAssembly features the module uses, not from running those versions. Every test ran on one Apple M2 Ultra; [Numerical contracts](/concepts/numerical-contracts/#platforms-the-contracts-were-tested-on) lists what was and was not tested. The module does not need WebAssembly exceptions. Rosetta for Linux (Docker Desktop's linux/amd64 containers on Apple silicon) mis-executes two x86-64 patterns V8 emits for f64x2 lane reads; the module avoids both. The module declares a 4 GiB maximum memory, which a browser or device may not supply; see [Limits, errors and memory](/concepts/limits-errors-memory/).

### Content Security Policy

The module's glue (wasm-bindgen) contains no `eval` and no `Function(` constructor, so no JavaScript `unsafe-eval` is needed. Compiling WebAssembly needs `wasm-unsafe-eval` in `script-src`. Allow the worker and asset origins your application uses.

## Stability

Each feature carries one of two labels, shown in the table above.

- **Stable**: the function is documented in the [API reference](/api/), tested against the independent references named in [Numerical contracts](/concepts/numerical-contracts/) (which says what each comparison covers and what it does not), and kept. Where a change alters the output of a stable function, the changelog says so.
- **Experimental**: the function works and is tested, but it promises less. Its options, defaults or result shape can change in any release, it can be removed, and its numerical contract says how far its values are checked (several are not claimed to match a reference bit for bit).

The label is attached to the feature, not to the entry point: most experimental functions are exported from the root next to the stable ones. `@topolab/tda/ladder` is experimental as a whole. `@topolab/tda/experimental` holds `prepareComplex` and `augmentedArrangement`, whose handles own memory inside WebAssembly.

The version is 0.4.1. A 0.x version promises no compatibility under semantic versioning; every change that affects a caller is listed in the changelog. The fields of a `TOO_LARGE` error marked as diagnostics in its type (`functionId`, `phaseId`, `recoveryMilliseconds`, `inUseBytes`) are not part of the stable API.

## Licence

MIT, "Copyright (c) 2026 topolab". Third-party notices are on [Licences](/licences/); the papers each method follows are on [References](/references/). Contact: dev@topolab.ai.
