# Third-Party Licenses

The WebAssembly binary distributed with this package
(`dist/persistent_cohomology.wasm`) is compiled from C++ sources that
statically link the libraries below. The package source is licensed MIT (see
LICENSE).

CGAL is no longer used, in any path. The weighted (regular) triangulation comes
from the Geogram Delaunay PSM; the min-enclosing-ball, Čech, bottleneck-distance,
farthest-point-subsampling, weak-witness and k-fold-cover computations are
original code in `src/geom/` (MIT, part of this package).

## GUDHI

- **License:** MIT
- **Version:** 3.11.0 (CI builds against `gudhi.3.11.0.tar.gz`; the maintainer
  toolchain uses the same headers at `/usr/local/include/gudhi`)
- **Source:** https://gudhi.inria.fr/
- **Copyright:** the upstream `LICENSE` file reads
  "Copyright (c) 2014-2019 The GUDHI developers."; the individual headers
  compiled here carry "Copyright (C) 2014 Inria". GUDHI is a project of Inria.
- **Components used:** Simplex tree, Persistent cohomology, Rips complex,
  Bitmap cubical complex, Zigzag persistence, distance functions.
- **Algorithms transcribed (not linked):** the weak witness complex enumeration
  (`Witness_complex.h`, `Witness_complex/all_faces_in.h`,
  `Active_witness/Active_witness.h`) and farthest-point subsampling
  (`choose_n_farthest_points.h`) are reimplemented in `src/geom/`, without
  GUDHI's CGAL-dependent `Euclidean_witness_complex` wrapper. Each
  transcription cites its source header.
- This package is an independent, unofficial WebAssembly build and is not
  affiliated with or endorsed by the GUDHI team.

GUDHI 3.11.0 `LICENSE`, reproduced in full:

```
MIT License

Copyright (c) 2014-2019 The GUDHI developers.

Permission is hereby granted, free of charge, to any person obtaining a copy
of this software and associated documentation files (the "Software"), to deal
in the Software without restriction, including without limitation the rights
to use, copy, modify, merge, publish, distribute, sublicense, and/or sell
copies of the Software, and to permit persons to whom the Software is
furnished to do so, subject to the following conditions:

The above copyright notice and this permission notice shall be included in all
copies or substantial portions of the Software.

THE SOFTWARE IS PROVIDED "AS IS", WITHOUT WARRANTY OF ANY KIND, EXPRESS OR
IMPLIED, INCLUDING BUT NOT LIMITED TO THE WARRANTIES OF MERCHANTABILITY,
FITNESS FOR A PARTICULAR PURPOSE AND NONINFRINGEMENT. IN NO EVENT SHALL THE
AUTHORS OR COPYRIGHT HOLDERS BE LIABLE FOR ANY CLAIM, DAMAGES OR OTHER
LIABILITY, WHETHER IN AN ACTION OF CONTRACT, TORT OR OTHERWISE, ARISING FROM,
OUT OF OR IN CONNECTION WITH THE SOFTWARE OR THE USE OR OTHER DEALINGS IN THE
SOFTWARE.
```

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

## Eigen — include path only, NOT compiled in

- **License:** Mozilla Public License 2.0 (MPL-2.0)
- **Source:** https://eigen.tuxfamily.org/
- **Status:** `scripts/build_ph.sh` still passes `-I$EIGEN_INCLUDE_DIR` when it
  finds Eigen, but no translation unit in this package includes an Eigen
  header (`grep -rn Eigen src/` finds nothing), and no Eigen code reaches the
  shipped `.wasm`. It is listed here only so the include path is not mistaken
  for an undeclared dependency. Eigen is not required to build this package.

## rhomboidtiling — test-fixture generator only, NOT distributed

- **License:** MIT (but CGAL-bound, so GPL/LGPL at link time)
- **Source:** https://github.com/geoo89/rhomboidtiling
- **Status:** Not vendored, not linked, not transcribed. The reference
  implementation of Corbet–Kerber–Lesnick–Osang's rhomboid bifiltration is used
  by `test/native/gen_kfold_fixture.py` as an out-of-tree ORACLE GENERATOR to
  produce `test/native/kfold_fixture.txt`. Building it requires CGAL, which is
  why it stays out of this repository entirely;
  `src/geom/kfold_cover.hpp` was written from the published papers
  (Edelsbrunner–Osang, SoCG 2018 and arXiv:2011.03617), not from its source.
  Only the generated numerical data is committed here, and data produced by a
  program is not a derivative work of that program.

## Emscripten

- **License:** MIT
- **Version:** 4.0.15 (CI and the maintainer toolchain)
- **Source:** https://emscripten.org/
- **Used for:** Compiling the C++ sources to WebAssembly; portions of the
  Emscripten runtime are embedded in the generated `.mjs` loader.

### Emscripten runtime libraries linked into the shipped binary

Emscripten links its own C and C++ runtime into every binary it produces.
These are not dependencies this package chooses or vendors, but they are
present in the distributed `dist/persistent_cohomology.wasm` and
`dist/persistent_cohomology.mjs`, so they are listed here:

- **musl libc** — MIT. Emscripten's C standard library, derived from musl.
  Source: https://musl.libc.org/ and `emscripten/system/lib/libc/musl`.
- **libc++** — Apache-2.0 WITH LLVM-exception. The C++ standard library;
  `std::vector`, `std::map`, `std::sort` and friends used throughout this
  package resolve into it.
- **libc++abi** — Apache-2.0 WITH LLVM-exception. C++ ABI support, including
  the exception machinery behind the `-fwasm-exceptions` build.
- **compiler-rt** — Apache-2.0 WITH LLVM-exception. Compiler builtins.

The LLVM exception to Apache-2.0 exists precisely to allow static linking into
a differently-licensed binary without imposing attribution on the binary's
users. All four are permissive and compatible with this package's MIT license.
Full texts ship with the Emscripten SDK
(`emsdk/upstream/emscripten/LICENSE`, and the LLVM `LICENSE.TXT`).
