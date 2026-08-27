# Third-Party Licenses

The WebAssembly binary distributed with this package (`dist/persistent_cohomology.wasm`)
is compiled from C++ sources that statically link the libraries below. Because the
binary statically links CGAL components licensed under the GPL-3.0-or-later, **the
distributed binary as a whole is licensed under GPL-3.0-or-later** (see LICENSE).

## GUDHI

- **License:** MIT
- **Source:** https://gudhi.inria.fr/
- **Copyright:** Inria
- **Components used:** Alpha complex, Simplex tree, Persistent cohomology,
  Bottleneck distance, Rips complex, Čech complex, Euclidean weak witness
  complex, Bitmap cubical complex, Zigzag persistence, distance functions.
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

## CGAL (Computational Geometry Algorithms Library)

- **License:** GPL-3.0-or-later for the dD Triangulations package
  (`Delaunay_triangulation.h`, `Regular_triangulation.h`, used by the alpha
  complex); LGPL-3.0-or-later for the `Epick_d` kernel and other base
  components. Commercial licenses are available from GeometryFactory
  (https://geometryfactory.com/) for use cases incompatible with the GPL.
- **Source:** https://www.cgal.org/
- **Copyright:** GeometryFactory SARL, Inria, and CGAL contributors
- **Note:** The GPL-licensed dD Triangulations code is statically compiled into
  the WASM binary; this is what places the binary under GPL-3.0-or-later.

## Boost

- **License:** Boost Software License 1.0 (BSL-1.0)
- **Source:** https://www.boost.org/
- **Components used:** boost/range, boost/intrusive, boost/graph (via GUDHI).

## Eigen

- **License:** Mozilla Public License 2.0 (MPL-2.0)
- **Source:** https://eigen.tuxfamily.org/
- **Used via:** CGAL and GUDHI geometric computations.

## Emscripten

- **License:** MIT
- **Source:** https://emscripten.org/
- **Used for:** Compiling the C++ sources to WebAssembly; portions of the
  Emscripten runtime are embedded in the generated `.mjs` loader.
