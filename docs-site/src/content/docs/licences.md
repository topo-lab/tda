---
title: Licences
description: The licence of @topolab/tda, the software its code derives from, and its third-party notices.
---

## Licence


`@topolab/tda` is released under the MIT License, "Copyright (c) 2026 topolab". The full text is the `LICENSE` file in the package.

## Code derived from other software


### LEMON

LEMON 1.3.1, a C++ graph and optimisation library of the Egerváry Research Group on Combinatorial Optimization (EGRES), [lemon.cs.elte.hu](https://lemon.cs.elte.hu/). Boost Software License 1.0, "Copyright (C) 2003-2013 Egervary Jeno Kombinatorikus Optimalizalasi Kutatocsoport".

### Geogram

B. Lévy. Geogram (Delaunay PSM). BSD-3-Clause.

## Third-party notices


The WebAssembly modules are compiled from this package's Rust crates, the diagram-distance code of `@topolab/ot`, the wasm-bindgen runtime crates and the Rust standard library. The full notices and licence texts are in `THIRD_PARTY_LICENSES.md` in the package and at [topolab.ai/licenses/](https://topolab.ai/licenses/).

| Component | Licence | What is included |
|---|---|---|
| GUDHI 3.11.0 `choose_n_farthest_points` | MIT, Copyright (C) 2016 Inria | An edited Rust port: the farthest-point sampling of the witness landmarks |
| LEMON 1.3.1 `NetworkSimplex` | BSL-1.0 | Parts translated to Rust: the network simplex pivot of `diagramWasserstein` (the module `distances` of the crate `topolab-tda`, which is `MIT AND BSL-1.0`) |
| Geogram (Delaunay PSM) | BSD-3-Clause | Conventions followed by the regular triangulations |
| musl libc `exp`, `log`, `pow`, `hypot` (with Arm optimized-routines) | MIT, Copyright © 2005-2020 Rich Felker, et al.; Copyright (c) 2018, Arm Limited | Ported operation for operation, so every target gives the same bits |
| musl `hypotl`; LLVM compiler-rt `fp_add_impl.inc`, `fp_mul_impl.inc` | MIT; Apache-2.0 WITH LLVM-exception | The software binary128 arithmetic of the coupled alpha complex: `hypot` transcribed, addition and multiplication following their structure |
| `libm` 0.2.16 | MIT (with musl, CORE-MATH, Sun, FreeBSD and Arm notices) | `hypot`, `sin` and `cos` of the ellipsoid and wing builders |
| wasm-bindgen, wasm-bindgen-shared 0.2.129 | MIT OR Apache-2.0 | Runtime crates in both modules; the generated JavaScript glue |
| js-sys 0.3.106; futures-core, futures-task, futures-util 0.3.34; pin-project-lite 0.2.17; slab 0.4.12 | MIT OR Apache-2.0 (slab: MIT) | Runtime crates in `tda.wasm` |
| once_cell 1.21.4, cfg-if 1.0.5 | MIT OR Apache-2.0 | Runtime crates in both modules |
| unicode-ident 1.0.26 | (MIT OR Apache-2.0) AND Unicode-3.0 | A dependency of wasm-bindgen-shared, in both modules |
| Rust standard library (toolchain 1.98.1), with dlmalloc 0.2.13, hashbrown and compiler_builtins | MIT OR Apache-2.0; Unicode-3.0 for `core`'s Unicode tables | Linked into both modules by the compiler |

Where a crate is offered as "MIT OR Apache-2.0", the package takes the MIT branch. The commutative-ladder module (`ladder.wasm`) is the package's ladder crates, with wasm-bindgen and the crates marked above.
