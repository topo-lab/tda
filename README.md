# topolab TDA

[![npm](https://img.shields.io/npm/v/%40topolab%2Ftda?label=npm)](https://www.npmjs.com/package/@topolab/tda)
[![PyPI](https://img.shields.io/pypi/v/topolab-tda?label=PyPI)](https://pypi.org/project/topolab-tda/)
[![crates.io](https://img.shields.io/crates/v/topolab-tda?label=crates.io)](https://crates.io/crates/topolab-tda)
[![docs.rs](https://img.shields.io/docsrs/topolab-tda?label=docs.rs)](https://docs.rs/topolab-tda)
[![licence](https://img.shields.io/badge/licence-MIT-blue)](LICENSE)

Topological data analysis in Rust, with packages for TypeScript, Python and Rust. topolab TDA builds a filtered complex from points or from an image, computes its persistent homology, and compares or summarises the diagrams.

The three packages call one Rust engine. In a browser and in Node.js it runs as WebAssembly; in Python and in Rust it runs natively. Native and WebAssembly builds give the same bits.

- [Documentation](https://topolab.ai/tda/docs/): getting started, guides and concepts in TypeScript, Python and Rust
- [API reference](https://topolab.ai/tda/docs/api/): every function and option in the three languages
- [Playground](https://topolab.ai/tda/playground): the library running in the browser
- [Benchmarks](https://topolab.ai/tda/docs/benchmarks/)

## Install

| Language | Package | Install | Needs |
|---|---|---|---|
| TypeScript, JavaScript | [`@topolab/tda`](https://www.npmjs.com/package/@topolab/tda) on npm | `npm install @topolab/tda@0.6.0` | Node.js 22 or later, or a browser with WebAssembly SIMD, bulk memory and reference types |
| Python | [`topolab-tda`](https://pypi.org/project/topolab-tda/) on PyPI | `pip install topolab-tda==0.4.0` | Python 3.10 or later, NumPy 1.23 or later |
| Rust | [`topolab-tda`](https://crates.io/crates/topolab-tda) on crates.io | `cargo add topolab-tda@0.4.0` | Rust 1.85 or later |

None of them needs a C or C++ compiler. Each package's README says what it needs and what it was tested on: [npm](README.npm.md), [Python](python/README.md), [Rust](rust/tda-core/README.md).

## First computation

The Rips persistence of the corners of a unit square, in each language.

TypeScript:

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

Python:

```python
import topolab_tda as tda

# The corners of a unit square. The four components merge as the edges
# appear at distance 1; the loop they close is created then and is filled at
# the diagonal, 2^(1/2).
points = [[0, 0], [1, 0], [1, 1], [0, 1]]
diagram = tda.rips_persistence(points, max_dim=1)

print(diagram.scale)             # edge_length
print(diagram.pairs[0].tolist()) # [[0.0, 1.0], [0.0, 1.0], [0.0, 1.0], [0.0, inf]]
print(diagram.pairs[1].tolist()) # [[1.0, 1.4142135623730951]]
```

Rust:

```rust
use topolab_tda::rips::{rips_from_points, RipsOptions};

// The corners of a unit square, row-major (x, y). The four components merge as the edges
// appear at distance 1; the loop they close is created then and is filled at the diagonal, 2^(1/2).
let points = [0.0, 0.0, 1.0, 0.0, 1.0, 1.0, 0.0, 1.0];
let pairs = rips_from_points(&points, 2, &RipsOptions::default())?;

// (dimension, birth, death) of each pair.
let rows: Vec<(u32, f64, f64)> = pairs.iter().map(|p| (p.dim, p.birth, p.death)).collect();
println!("{rows:?}");
// [(0, 0.0, 1.0), (0, 0.0, 1.0), (0, 0.0, 1.0), (0, 0.0, inf), (1, 1.0, 1.4142135623730951)]
```

A class that still persists at the end of the computed filtration has an infinite death. Rips values are edge lengths, twice the radius of the balls ([Filtrations and scales](https://topolab.ai/tda/docs/concepts/filtrations-and-scales/)).

## What it computes

- Complexes of point clouds: alpha (unweighted or weighted), Rips, Čech and Delaunay–Čech, witness, order-k Delaunay mosaic, ellipsoid, wing, box, chromatic and coupled alpha complexes. Colour subsets and nested layers share simplex indices.
- Cubical complexes of images and volumes.
- Persistent homology of any filtered complex, over Z/p for every prime p up to 2^31 − 1.
- Zigzag persistence, and vineyards: the classes of a diagram followed through a homotopy.
- Two-parameter persistence over Z/2, and persistence modules over commutative ladders.
- Representative cycles and cocycles of Rips persistence, and volume-optimal cycles.
- The exact bottleneck and Wasserstein distances between diagrams, with the matching.
- Betti numbers and curves, persistence landscapes and persistence images.

Every feature is labelled Stable or Experimental: the tables are in the [npm](README.npm.md#what-it-computes) and [Python](python/README.md#what-it-computes) READMEs. [docs/NUMERICAL_CONTRACTS.md](docs/NUMERICAL_CONTRACTS.md) says which independent reference each feature is tested against, and how far.

## The repository

| Path | Contents | Published as |
|---|---|---|
| [`rust/tda-core`](rust/tda-core) | The engines, in pure Rust | `topolab-tda` on crates.io |
| [`rust/tda-wasm`](rust/tda-wasm), [`rust/tda-ladder-wasm`](rust/tda-ladder-wasm) | The WebAssembly bindings of the engines (wasm-bindgen) | Part of `@topolab/tda` |
| [`src`](src) | The TypeScript API over the two WebAssembly modules | `@topolab/tda` on npm |
| [`python`](python) | The Python package: the same engines, compiled into the wheel | `topolab-tda` on PyPI |
| [`rust/memory-phase`](rust/memory-phase) | Support crate: allocation sizes that cannot overflow on 32-bit WebAssembly | `topolab-memory-phase` on crates.io |
| [`rust/musl-math`](rust/musl-math) | Support crate: musl's `exp`, `log`, `pow` and `hypot`, with the same bits on every target | `topolab-musl-math` on crates.io |
| [`docs`](docs) | Numerical contracts, design notes and the list of references | |
| [`test`](test), [`benchmarks`](benchmarks) | The npm package's tests with their recorded fixtures; timings and comparisons with other libraries | |
| [`examples`](examples), [`demos`](demos) | Usage examples and demo pages | |

The documentation at [topolab.ai/tda/docs](https://topolab.ai/tda/docs/) is built from a separate repository; report a problem with it in this repository's issues.

`cargo add topolab-tda@0.4.0` brings in the two support crates by itself; the Python wheel and the npm package have them compiled in.

[MANUAL.md](MANUAL.md) is the full manual of the TypeScript package. The tests run every example in it as written.

## Build from source

The build needs Rust 1.98.1 with the `wasm32-unknown-unknown` target, `wasm-bindgen-cli` 0.2.129, binaryen 132 (`wasm-opt`, `wasm-dis`) and Node.js 22 or later.

```bash
git clone https://github.com/topo-lab/tda.git
cd tda
npm ci
npm run build       # the TypeScript API and the two WebAssembly modules, into dist/
npm test            # the npm package's tests
npm run test:rust   # the crates: rustfmt, clippy and the native tests
```

`python/ci.sh <work directory>` builds the wheel and the source distribution and tests them in fresh virtual environments; it needs uv and the build above. [CONTRIBUTING.md](CONTRIBUTING.md) has the other commands and the rules for fixtures and reference results.

## Citing

To cite the software, use [CITATION.cff](CITATION.cff), which GitHub shows under "Cite this repository". The papers each method follows are listed in [docs/REFERENCES.md](docs/REFERENCES.md) and on the documentation's [References](https://topolab.ai/tda/docs/references/) page; cite them for the research the library implements.

## Security

Report security issues privately, as [SECURITY.md](SECURITY.md) describes, not in a public issue.

## Licence

MIT ([LICENSE](LICENSE)). Third-party notices are in [THIRD_PARTY_LICENSES.md](THIRD_PARTY_LICENSES.md).
