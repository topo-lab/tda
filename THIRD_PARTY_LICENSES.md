# Third-Party Licenses

The WebAssembly binary distributed with this package
(`dist/persistent_cohomology.wasm`) is compiled from C++ sources that
statically link the libraries below. All of them are permissively licensed;
the package as a whole is distributed under the MIT license (see LICENSE).

CGAL is no longer used: the weighted (regular) triangulation comes from the
Geogram Delaunay PSM, the Čech/min-enclosing-ball and bottleneck-distance
computations are original code in `src/geom/` (MIT, part of this package).

## GUDHI

- **License:** MIT
- **Source:** https://gudhi.inria.fr/
- **Copyright:** Inria
- **Components used:** Simplex tree, Persistent cohomology, Rips complex,
  Bitmap cubical complex, Zigzag persistence, distance functions.
- GUDHI is a project of Inria. This package is an independent, unofficial
  WebAssembly build and is not affiliated with or endorsed by the GUDHI team.

## Geogram (Delaunay PSM)

- **License:** BSD-3-Clause
- **Source:** https://github.com/BrunoLevy/geogram.psm.Delaunay
- **Copyright:** Bruno Levy
- **Pinned commit:** `0bcf18b30d828a6840cf573220f88d2fdcf18631`
- **License record:** `third_party/geogram_delaunay/LICENSE`
- **Components used:** `RegularWeightedDelaunay3d` / `RegularWeightedDelaunay2d`
  ("BPOW" / "BPOW2d") weighted regular triangulations and the bundled robust
  predicates, backing the weighted alpha complex.

## Boost

- **License:** Boost Software License 1.0 (BSL-1.0)
- **Source:** https://www.boost.org/
- **Components used:** header-only utilities via GUDHI.

## Eigen

- **License:** Mozilla Public License 2.0 (MPL-2.0)
- **Source:** https://eigen.tuxfamily.org/
- **Used via:** GUDHI geometric computations (header-only).

## Emscripten

- **License:** MIT
- **Source:** https://emscripten.org/
- **Used for:** Compiling the C++ sources to WebAssembly; portions of the
  Emscripten runtime are embedded in the generated `.mjs` loader.
