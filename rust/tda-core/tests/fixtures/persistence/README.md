# Persistence fixtures: the C++ reducer's diagrams

`cases.txt` holds what the C++ reducer of `archive/cpp:test/native/twist_persistence.hpp`
computes, for `rust/tda-core/tests/persistence.rs`, which checks that the
Rust port (`tda_core::persistence`) gives the same pairs, dimension by
dimension and in the same order, bit for bit, by homology, cohomology and
auto.

## Contents

30 cases, each over the fields 2, 3, 5, 7, 46337 and 2147483647 (180
diagrams), 876 KB, all built through the public API of @topolab/tda-wasm 0.3:

- 23 simplicial complexes: `ripsComplex` of points and of distance matrices
  (one with `Infinity` entries), `alphaComplex` in 3D (random points,
  weighted points, a 3 x 3 x 3 grid), `coupledAlphaComplex` in 2D (every
  point a survivor, and two colours), `cechComplex` and
  `delaunayCechComplex`; and hand-made complexes given to the API as arrays:
  RP^2 (twice), the Klein bottle (H1 and H2 over Z/2 differ from the odd
  fields), the 7-vertex torus, S^2, S^3, a clique complex of ties with both
  signs of zero, a hollow and a filled tetrahedron, vertices only, one vertex
  at -0. Stored: the arrays the builder returned (`vertices`, increasing
  within a simplex, `offsets`, `filtrations`), and per field the diagram of
  `persistence(complex, { coeff })`: the Rust core validates the complex
  and puts it in the documented order, and the C++
  `persistence_diagram_auto` reduces it.
- 7 cubical grids of 1, 4, 5 and 6 axes (2D and 3D grids go to other
  engines): the image as the API takes it (`shape` in NumPy order, the last
  axis fastest, and `data`), the cells of `cubicalComplex(image)` (bitmap
  positions with the first axis of the reversed shape fastest, as the engine
  numbers them), and per field the diagram of `cubicalPersistence(image,
  { coeff })`, which reduces those cells with the same C++ reducer (as a
  general cell complex).

A diagram is stored as the API returns it: one `pairs <field> <dimension>`
line of `birth death` values per dimension from 0 to the top one, empty
dimensions included, in the API's order. Values that must survive bit for
bit (filtrations, births, deaths, image data) are the shortest decimal that
reads back to the same double, with `inf`, `-inf` and `-0` spelled out;
Rust's parser is correctly rounded, so the test reads back every bit. The
format is a text file so that the test needs no JSON parser (tda-core has no
dependencies).

## Provenance

Recorded on 2026-10-11 by

```bash
npm ci && npm run build:wasm && npm run build:ts   # BUILD_MODE=release
node rust/tda-core/tests/fixtures/persistence/generate.mjs dist \
  "tda-wasm 2bfbddcb (main), npm run build:wasm (release) && npm run build:ts"
```

from a build of tda-wasm at commit `2bfbddcb0cd15a5e9e95101d84a02e4a91f5019d`
(main after the 0.3 API, PR #24; the reducer and the Rust core as they are
there) with Emscripten 4.0.15, rustc 1.98.1 and Node v24.4.0. The same lines
head `cases.txt`. Every input comes from a seeded generator: a second run on
the same build wrote the same bytes. Regenerate only from the generator, and
only against a build of the C++ reducer (main at `2bfbddcb`: since PR #25
the module reduces with the Rust port, and from 2026-10-11 the C++ reducer
was `archive/cpp:test/native/twist_persistence.hpp`, outside the module; since
2026-10-16 it is `archive/cpp:test/native/twist_persistence.hpp`).

## Independent check

`gudhi_check.py` compares every diagram of the file, as a multiset of
(dimension, birth, death) with every bit, with GUDHI's (`SimplexTree` and
`CubicalComplex` persistence; GUDHI drops the pairs of length zero as the
reducer does) for the fields up to 46337, GUDHI's own limit, and with an
exact column reduction over Z/p written in the script for 2147483647. All
180 agree (GUDHI 3.12.0); that reduction agrees with GUDHI on every case
over Z/2, Z/3 and Z/46337 as well. GUDHI is a development-time oracle:
installed outside the checkout, never a dependency.
