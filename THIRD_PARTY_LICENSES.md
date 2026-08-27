# Third-Party Licenses

The WebAssembly binary distributed with this package
(`dist/persistent_cohomology.wasm`) is compiled from C++ sources that
statically link the libraries below. The package source is licensed MIT (see
LICENSE).

CGAL is no longer used, in any path. The weighted (regular) triangulation comes
from the Geogram Delaunay PSM; the min-enclosing-ball, Čech, bottleneck-distance,
farthest-point-subsampling and weak-witness computations are original code in
`src/geom/` (MIT, part of this package).

## GUDHI

- **License:** MIT
- **Source:** https://gudhi.inria.fr/
- **Copyright:** Inria
- **Components used:** Simplex tree, Persistent cohomology, Rips complex,
  Bitmap cubical complex, Zigzag persistence, distance functions.
- **Algorithms transcribed (not linked):** the weak witness complex enumeration
  (`Witness_complex.h`, `Witness_complex/all_faces_in.h`,
  `Active_witness/Active_witness.h`) and farthest-point subsampling
  (`choose_n_farthest_points.h`) are reimplemented in `src/geom/`, without
  GUDHI's CGAL-dependent `Euclidean_witness_complex` wrapper. Each
  transcription cites its source header.
- GUDHI is a project of Inria. This package is an independent, unofficial
  WebAssembly build and is not affiliated with or endorsed by the GUDHI team.

## Hera

- **License:** BSD-3-Clause for the selectively vendored components listed
  below. Hera as a whole is GPL-3, but its own `license.txt` grants these
  components an additional BSD-3-Clause license.
- **Pinned commit:** `afeff7fd1a0e16e371060dbda03bd6cec230ecd0`
- **License record:** `third_party/hera/HERA-LICENSE.txt`
- **Components vendored:**
  - common: `include/hera/common.h`, `include/hera/common/`,
    `include/hera/dnn/`
  - bottleneck: `include/hera/bottleneck.h`, `include/hera/bottleneck/`
  - Wasserstein: `include/hera/wasserstein.h`,
    `include/hera/wasserstein_pure_geom.hpp`, `include/hera/wasserstein/`
- **Components used:** Wasserstein auction solver and its common/DNN support.
- **Explicit exclusion:** Hera's GPL-only `matching` code and PHAT are not
  vendored or compiled. The bundled Catch2 test dependency is also excluded.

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
