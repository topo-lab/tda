# @topolab/tda

topolab TDA is topological data analysis for the browser and Node.js, in Rust compiled to WebAssembly. It builds a filtered complex from points or from an image, computes its persistent homology, and compares or summarises the diagrams. Everything runs on the caller's machine, with no runtime dependency and nothing native to install.

## Install

```bash
npm install @topolab/tda@0.6.0
```

The package is ES-module only and has no runtime dependencies. It needs Node.js 22 or later, or a browser with WebAssembly SIMD, bulk memory and reference types. The WebAssembly module, `tda.wasm`, about 2.3 MB (about 0.9 MB gzipped), is part of the package.

| | Needs | Tested |
|---|---|---|
| Node.js | 22 or later | 22 and 24 |
| Browsers | WebAssembly SIMD, bulk memory and reference types: Chrome 96, Firefox 89, Safari 16.4 or later by the feature list | current Chrome, Edge, Firefox and WebKit (Playwright), macOS Safari and Safari in the iOS 27.1 Simulator, direct and bundled by Vite, esbuild and webpack |
| Operating systems | none beyond the above | macOS (arm64) and a Linux container; **not** Windows, native Linux x86-64, Android or a physical iPhone or iPad |

The minimum browser versions come from the WebAssembly features the module uses, not from running those versions. Compiling WebAssembly needs `wasm-unsafe-eval` in `script-src`.

### Loading the WebAssembly module

Call `await load()` once per thread before the functions that need the module; until it resolves they throw `Error('@topolab/tda is not loaded: await load() first')`. `unload()` drops the module so that its memory can be reclaimed, `isLoaded()` says whether it is loaded, and `version()` gives the version it was built as. `load()` without an argument reads the binary next to the package's code, `new URL('./tda.wasm', import.meta.url)`:

- **Node** reads the file with `fs`.
- **A bundler** that understands `new URL(…, import.meta.url)` emits `tda.wasm` as an asset and rewrites the URL; the browser then fetches it. Vite 8 and webpack 5 do. esbuild does not: it leaves the expression as it is, and `import.meta.url` is then the bundle's own URL, so copy the package's `dist/tda.wasm` next to the bundle (and, if you use `./ladder`, its `dist/ladder/tda_ladder_bg.wasm` into a `ladder` folder there), or pass `load` a URL.
- **Otherwise** serve `@topolab/tda/tda.wasm` yourself and pass its URL, or pass the bytes, a `Response` (or a promise of one) or a compiled `WebAssembly.Module`: `await load('/assets/tda.wasm')`, `await load(fetch(url))`, `await load(bytes)`.

Every call is synchronous and the module is single-threaded, so a long computation on the main thread freezes the page. In a Web Worker, await `load()` in the worker inside the `try` of its message handler, so that a failed load is posted back too, and post results back: they are plain data. See [Threads and workers](https://topolab.ai/tda/docs/concepts/threads-and-workers/).

## First computation

Save as `quickstart.mjs` in a project that has the package installed and run `node quickstart.mjs`.

```js
import { load, pointCloud, ripsPersistence } from '@topolab/tda';

await load(); // once, before the first call

// The corners of a unit square. The four components merge as the edges
// appear at distance 1; the loop they close is created then and is filled at
// the diagonal, 2^(1/2).
const points = pointCloud([[0, 0], [1, 0], [1, 1], [0, 1]]);
const diagram = ripsPersistence(points, { maxDim: 1 });

console.log(diagram.scale);                // 'edgeLength'
console.log(Array.from(diagram.pairs[0])); // [0, 1, 0, 1, 0, 1, 0, Infinity]
console.log(Array.from(diagram.pairs[1])); // [1, 1.4142135623730951]
```

`pairs[k]` is a flat array `[birth, death, birth, death, …]` for the homology of dimension `k`. A death of `Infinity` means the class still persists at the end of the computed filtration; with a finite cutoff, it may be destroyed at a larger scale. The comment after each `console.log` is the value it prints, written as JavaScript. Rips values are edge lengths, twice the radius of the balls (see [Filtrations and scales](https://topolab.ai/tda/docs/concepts/filtrations-and-scales/)).

## What it computes

| Feature | Functions | Status |
|---|---|---|
| Alpha complex, unweighted or weighted (points in 3D) | `alphaComplex`, `alphaPersistence` | Stable |
| Rips complex, persistence and representatives | `ripsComplex`, `ripsPersistence` | Experimental |
| Čech and Delaunay–Čech complexes | `cechComplex`, `cechPersistence`, `delaunayCechComplex` | Stable |
| Euclidean (weak) witness complex | `witnessComplex` | Experimental |
| Cubical complexes of images and volumes, T- and V-constructions | `cubicalComplex`, `cubicalPersistence` | Stable (V-construction experimental) |
| Ellipsoid complex (Rips-type, a flag complex) | `ellipsoids`, `ripsTypeEllipsoidComplex`, `ripsTypeEllipsoidPersistence` | Experimental |
| Ellipsoidal Čech complex (a nerve) | `ellipsoidalCechComplex`, `ellipsoidalCechPersistence` | Experimental |
| Wing complex (2D, a flag complex) | `wings`, `wingComplex`, `wingPersistence` | Experimental |
| Box filtration (2D and 3D) | `boxFiltration`, `boxFiltrationPersistence` | Experimental |
| order-k Delaunay mosaic (multicover, fixed k) | `orderKDelaunayMosaic`, `orderKDelaunayMosaicPersistence` | Stable |
| Chromatic and coupled alpha (2D and 3D) | `chromaticAlphaComplex` (pass `layers` for nested layers), `coupledAlphaComplex`, `chromaticSubcomplexIndices` | Experimental |
| Persistent homology of any explicit complex | `persistence` | Stable |
| Zigzag persistence | `zigzagPersistence`, `insertOp`, `removeOp` | Stable |
| Vineyards: the classes of a diagram followed through a homotopy of the values, of images and of moving point clouds | `vineyard`, `cubicalVineyard`, `ripsVineyard` | Stable |
| Commutative ladders CL(n): decomposition for n ≤ 4, interval approximation for any n | `@topolab/tda/ladder` | Experimental |
| Bottleneck and Wasserstein distances, exact, with the matching | `diagramBottleneck`, `diagramWasserstein` | Stable |
| Betti numbers and curves, persistence landscapes, persistence images | `bettiNumbers`, `bettiCurve`, `persistenceLandscape`, `persistenceImage` | Experimental |
| Volume-optimal cycles ((n−1)-homology in Rⁿ) | `volumeOptimalCycles` | Experimental |
| Prepared complexes | `prepareComplex` (`@topolab/tda/experimental`) | Experimental |

Persistence takes coefficients in Z/p for every prime p up to 2^31 − 1 (default 2); zigzag persistence is over Z/2.

Each feature carries one of two labels, shown in the table above.

- **Stable**: the function is documented in the [API reference](https://topolab.ai/tda/docs/api/), tested against the independent references named in [Numerical contracts](https://topolab.ai/tda/docs/concepts/numerical-contracts/) (which says what each comparison covers and what it does not), and kept. Where a change alters the output of a stable function, the changelog says so.
- **Experimental**: the function works and is tested, but it promises less. Its options, defaults or result shape can change in any release, it can be removed, and its numerical contract says how far its values are checked (several are not claimed to match a reference bit for bit).

A 0.x version promises no compatibility under semantic versioning; every change that affects a caller is listed in the changelog.

## Documentation

- [Documentation](https://topolab.ai/tda/docs/)
- [Getting started](https://topolab.ai/tda/docs/getting-started/)
- [API reference](https://topolab.ai/tda/docs/api/)
- [Benchmarks](https://topolab.ai/tda/docs/benchmarks/)
- [Playground](https://topolab.ai/tda/playground)
- [Licences](https://topolab.ai/licenses/)

## Security

Please report security issues privately, not in a public issue, by email to security@topolab.ai.

## Licence

MIT, "Copyright (c) 2026 topolab". The full text is the `LICENSE` file in the package. Third-party notices are on [Licences](https://topolab.ai/tda/docs/licences/); the papers each method follows are on [References](https://topolab.ai/tda/docs/references/). The full notices and licence texts are in `THIRD_PARTY_LICENSES.md` in the package and at [topolab.ai/licenses/](https://topolab.ai/licenses/).
