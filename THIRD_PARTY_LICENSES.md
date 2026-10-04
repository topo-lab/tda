# Third-Party Licenses

The WebAssembly binary distributed with this package
(`dist/persistent_cohomology.wasm`) is compiled from C++ sources that
statically link the libraries below. The package source is licensed MIT (see
LICENSE).

A second binary, `dist/rs/tda_core_wasm_bg.wasm` with its loader
`dist/rs/tda_core_wasm.js`, is compiled from the Rust crates in `rust/`; its
third-party content is listed under "Rust core" below.

CGAL is no longer used, in any path. The weighted (regular) triangulation comes
from the Geogram Delaunay PSM; the min-enclosing-ball, Čech, bottleneck-distance,
farthest-point-subsampling, weak-witness, Rips-type-ellipsoid,
ellipsoidal-Čech, 2D wing-complex and k-fold-cover computations are original
code in `src/geom/` (MIT, part of this package). The wing complex is a first
public implementation of Weng–Zhao 2026 (CC-BY paper; no reference code is
used). The ellipsoidal Čech complex is written from Giunti–Hill–Ye 2026 (CC-BY
paper); its reference implementation is unlicensed and was not built — see
below.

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


## Ripser

- **License:** MIT (`third_party/ripser/COPYING.txt`) plus the enhancement-grant
  clause in `third_party/ripser/CONTRIBUTING.txt` (also inlined in the
  `ripser.cpp` header). Publishing library-embed enhancements without a
  separate written license grants Ulrich Bauer a perpetual non-exclusive
  license to those enhancements — the same style of clause already accepted
  for the vendored Hera components.
- **Upstream:** https://github.com/Ripser/ripser
- **Pinned commit:** `01add51ff64aaf40889483260cc5c3b7d0f2a1e7`
  (`third_party/ripser/RIPSER-COMMIT.txt`)
- **Second pinned commit — the `tight-representative-cycles` branch:**
  `f5452008659775f4d8d7b57b60e3b11349b9bb90`, same repository, same author,
  same MIT licence and the same `CONTRIBUTING.txt` enhancement-grant clause
  (the branch does not modify either file). The representative-cycle code in
  the vendored `ripser.cpp` derives from it. It is **not** a descendant of the
  master pin above — it forked at `4fc9585` in January 2021 — so its diff was
  back-ported by hand rather than applied, and every line taken from it is
  itemized in `third_party/ripser/README.md`. Two sibling branches,
  `representative-cocycles` (`5cca59662bc5c5ffab16a6cd74d491442d0821d5`) and
  `representative-cycles` (`4d61b79efe086c5feef14ff059c8f4744bbd1519`), were
  read and not taken; nothing from them ships except upstream's own
  `print_chain` by-value fix, credited in the README delta.
- **Components used:** library-adapted `ripser.cpp` compiled with
  `-DRIPSER_AS_LIB` and `USE_COEFFICIENTS` (no `main`, pairs and
  representative cycles collected instead of printed). Robin-hood hashmap
  submodule is **not** vendored.
- **Entry points:** `computeRipsPersistenceRipser` /
  `computeRipsPersistenceRipserFromDistanceMatrix` /
  `computeRipsPersistenceRipserWithRepresentatives` /
  `computeRipsPersistenceRipserWithRepresentativesFromDistanceMatrix`. Does
  not replace the GUDHI `Rips_complex` construction path.
- **Local delta:** documented in `third_party/ripser/README.md` and
  `docs/RIPSER.md`.

## Not vendored: ellipsoid-complex reference implementations

None of the following ships in the `.wasm`, is redistributed, or is transcribed
into this repo. They are recorded here because they were consulted, because two
of them are run out of tree to generate test-fixture data
(`test/native/gen_ellipsoid_fixture.py`), because one was evaluated for
vendoring and rejected, and because the third could not be used at all — its
licence position is the reason, and recording that is the point.

### t-uda/ellphi — MIT, evaluated for vendoring, NOT vendored

- **License:** MIT (Copyright (c) 2025 Tomoki UDA) — verified against the
  repository's `LICENSE` file
- **Repository:** https://github.com/t-uda/ellphi
- **Evaluated at:** commit `303f7966e1749b5bd36fb0906b68049fb08d6aaa`
  (release 0.1.2); fixture generation uses the PyPI build of the same version
- **What it is:** an n-dimensional ellipse/ellipsoid tangency solver. Its core
  is `src/ellphi/_tangency_cpp_impl.cpp`, ~1200 lines behind a plain C ABI (no
  CPython API), with an optional Eigen path. It solves exactly the quantity our
  pair phase needs.
- **Evaluation.** It is solid. It reaches the same formulation we do — a 1-D
  root-find over the conic pencil with closed-form recovery of the tangency
  radius — and over 120 random 2D/3D pairs it agrees with our independent
  derivation to **5e-15**, i.e. machine precision. Its licence is compatible and
  it is commit-pinnable like Geogram and Hera.
- **Decision: do not vendor.** The reasons are integration cost, not quality:
  1. It is one function of what this builder needs. The ellipsoid fitting, the
     candidate pruning, the certified enclosure, the degenerate-input policy and
     the complex assembly would all still be ours, so vendoring would remove
     roughly 150 lines of arithmetic out of ~700.
  2. Interface mismatch. It takes packed conic coefficient vectors
     (upper-triangular quadratic part, linear part, constant) and returns through
     C-ABI status codes; we hold shape matrices and frames per point. The adapter
     would be comparable in size to the solver we would be avoiding.
  3. It would be the first non-header-only, non-`tdageom` translation unit in
     `src/geom/`, needing its own entry in `scripts/build_ph.sh`, plus its Eigen
     switch and its own error-handling convention, for no numerical gain.
  4. Its iteration policy is tuned for its own callers (algebraic-sigmoid Newton
     with failsafe fallbacks). Our fixtures depend on a *certified* two-sided
     enclosure of the radius, which the concave dual gives us directly and which
     ellphi does not expose.
  5. Keeping it external makes it a better *oracle*: an independent
     implementation we did not write is stronger evidence than the same code
     linked twice. It is the tight numerical pin in `test/native/test_ellipsoid.cpp`
     (1.4e-13 relative over 2232 edges).
- **How it is used:** installed from PyPI into a throwaway virtualenv and called
  from `test/native/gen_ellipsoid_fixture.py` to record `filtration_c` values.
  Not a build, test or runtime dependency of this package.

### a-zeg/ellipsoids — NO LICENCE, oracle data generator only

- **License:** **none.** There is no `LICENSE` file and the GitHub licence API
  returns 404. It therefore carries no grant to copy, modify or redistribute.
- **Repository:** https://github.com/a-zeg/ellipsoids
- **Pinned commit:** `d19c40cea6856c8434ba9fd98e1da5c1d5c0f217`
- **What it is:** the reference implementation accompanying arXiv:2408.11450, the
  paper `src/geom/ellipsoid_complex.hpp` implements.
- **How it is used:** read for understanding, and *run* out of tree to record
  fixture numbers. Algorithms are not copyrightable; our implementation is
  written from the paper, with the paper's propositions cited at each step. No
  line of it is copied, and nothing from it is redistributed here — the recorded
  fixture values are measurements of a computation, not its code.
- **Reproducing the fixtures** needs a local clone at that commit; the steps are
  in the header of `test/native/gen_ellipsoid_fixture.py`. Fixture regeneration
  is a maintainer task, not part of `npm test` or CI.

### shill1729/ellph — NO LICENCE, not built, not consulted for numbers

- **Repository:** https://github.com/shill1729/ellph, the implementation
  referenced by arXiv:2606.01548 for the minimal-intersection-radius computation
  that `src/geom/ellipsoid_cech.hpp` also computes.
- **Licence:** none. No LICENSE file; the GitHub licence API returns 404. Its
  dependency list includes **ALGLIB**, which is GPL/commercial dual-licensed and
  must never be vendored here (NFR-1), plus NLopt (LGPL for some algorithms) and
  Boost/Eigen.
- **Status:** not vendored, not linked, not transcribed, and — unlike
  `a-zeg/ellipsoids` — **not even built or run out of tree**. It contributes no
  number to any fixture or test. `src/geom/ellipsoid_cech.hpp` was written from
  the paper (Sections 2.1 and 2.3: the dual function of Eq. 1, the certificate of
  Eq. 4, Lemmas 2.8-2.11, Theorems 2.12-2.13 and 2.17, Proposition 2.18).
- **What we used as external checks instead**, precisely because the reference
  code is not usable: the paper's own *printed* Section 2.4 counterexample
  (three named ellipses in R^2 with a stated MIR of "approximately 4.87"), which
  is reproduced to 4.870561397481; the reduction to Welzl minimum enclosing balls
  in the isotropic limit, against code already oracled in this repo; and an
  independent primal verifier written for the purpose in
  `test/native/test_ellipsoid_cech.cpp`. A published number in a CC-BY paper
  carries no licence obligation on the code that reproduces it.
- The paper itself is CC BY 4.0, so quoting its statements and constants in
  comments and tests is fine with attribution, which is given at every use.

## Not vendored: zigzag persistence reference implementations

`computeZigzagPersistenceFast` (`src/geom/zigzag_fast.hpp`) is a clean-room
implementation of the FastZigzag conversion from its published paper. Nothing
below ships in the `.wasm`, is redistributed, or is transcribed into this repo.
They are recorded here because the decision of which route to take was made
against them, and because one of them cannot be used at all.

The algorithm itself is not a licensed object. Tamal K. Dey and Tao Hou, "Fast
Computation of Zigzag Persistence", ESA 2022, LIPIcs vol. 244, 43:1-43:15,
DOI 10.4230/LIPIcs.ESA.2022.43, arXiv:2204.11080, is published by Dagstuhl
under **CC BY 4.0**. Implementing a published algorithm from its text is what
this repository already does for the wing complex, the ellipsoidal Cech
complex, the box filtration and the volume-optimal cycles.

### Dionysus 2 — modified BSD, evaluated for vendoring, NOT vendored

- **License:** modified (3-clause) BSD — `LICENSE.txt`, "Dionysus Copyright (c)
  2017, The Regents of the University of California, through Lawrence Berkeley
  National Laboratory (subject to receipt of any required approvals from the
  U.S. Dept. of Energy). All rights reserved.", the three standard BSD
  conditions, and a *voluntary* enhancements grant-back paragraph of the same
  shape already accepted here for Hera and Ripser. `LEGAL.txt` adds the
  standard US Department of Energy government-purpose notice. Commercially
  usable, MIT-compatible, and not a close call.
- **Repository:** https://github.com/mrzv/dionysus
- **Evaluated at:** commit `a1703fe977f85540fa05b56e59192ba936173779`
  (2026-09-02, master)
- **What it is:** `include/dionysus/zigzag-cone.h` (121 lines) provides
  `make_zigzag_cone` and `init_zigzag_diagrams` — a permissively licensed
  implementation of the same FastZigzag idea, citing arXiv:2204.11080, plus the
  apex-representative work of arXiv:2502.17704. Its reducer
  (`ordinary-persistence.h`, `reduced-matrix.h/.hpp`, `reduction.h`, `chain.h`,
  `chain.hpp`, `fields/z2.h`, 937 lines together) is genuinely Boost-free.
- **Decision: do not vendor.** The licence was fine; the fit was not.
  1. **The interface does not match our input.** `make_zigzag_cone` is written
     over simplices identified by *vertex sets*: it builds cone cells with
     `Cell::join(w)`, tests membership with `contains(w)`, and recovers the
     right copy of a face through `LinkedMultiFiltration::index(cell, i)`, a
     search in a `boost::multi_index_container` keyed by the vertex set. This
     package's zigzag contract is integer cell ids with explicit boundaries and
     no vertex sets at all. Driving the upstream header would mean adapter
     types whose `join` and `contains` are fictions over a copy index — more
     code than the conversion is, and less honest about what it does.
  2. **Its filtration containers need Boost.MultiIndex.** `Filtration`,
     `LinkedMultiFiltration` and `Simplex` all pull in Boost. Boost is on the
     include path already (GUDHI needs it), so this was not fatal, but a
     `multi_index_container` lookup per boundary face is exactly the cost our
     own copy bookkeeping removes: we already know which copy of a face is live
     when a coface is inserted, because we walked the operations to find out.
  3. **Its reducer has no clearing.** `ordinary-persistence.h` carries
     `// TODO: add clearing optimization` and the `FastPersistence` alias has
     its clearing visitor commented out `// FIXME`. Clearing is the whole
     practical win available behind this conversion — the FastZigzag paper's
     own argument is that converting to a standard filtration lets any standard
     persistence optimisation apply for free — so vendoring the reducer would
     have meant vendoring the part we most wanted to change.
  4. **Amount of foreign code.** The two useful headers plus the reducer are
     ~1058 lines, against 400 lines of our own that fit our types exactly and
     that the whole differential harness can hold to account.
- **How it was used:** read as prior art. Nothing is copied from it, and the
  read-back rule in `src/geom/zigzag_fast.hpp` was verified against GUDHI's
  documented example and a Betti-number oracle, not against Dionysus.

### FZZ / FastZigzag (Dey and Hou) — NO LICENCE, must not be used

- **License: none.** `github.com/taohou01/fzz` and the mirror
  `github.com/TDA-Jyamiti/fzz` have no `LICENSE` or `COPYING` file; the GitHub
  licence API returns `null`. The only grant is a README paragraph: "This
  software was developed (and is copyrighted by) the CGTDA research group at
  Purdue University. Please do not redistribute this software. This program is
  for academic research use only." It also links PHAT, which is LGPL-3.0.
- **Status:** not vendored, not linked, not transcribed, and not translated
  line by line into any language. "Academic research use only" and "please do
  not redistribute" are each independently fatal for a product that ships a
  `.wasm`. It may be read; it was not. The *paper* is CC BY 4.0 and is what
  `src/geom/zigzag_fast.hpp` implements.

### HomCloud, RuCPD, giotto-ph — copyleft, not usable here

GPL-3.0-or-later, GPL-3.0-or-later (and it submodules FZZ), and AGPL-3.0
respectively. SPEC.md NFR-1 forbids a copyleft dependency in the WASM build.
The licence texts and the reasoning are quoted in `docs/ZIGZAG_BACKEND.md` §2.

## Rust crates linked into `dist/ladder/tda_ladder_bg.wasm`

The commutative-ladder engine (`ladder/`) is this package's own code (MIT).
Its core crate `tda-ladder` has no dependencies. The wasm surface
`tda-ladder-wasm` links, through wasm-bindgen 0.2.128 (versions pinned in
`ladder/Cargo.lock`):

- **wasm-bindgen** 0.2.128, **wasm-bindgen-shared** 0.2.128 — MIT OR
  Apache-2.0. https://github.com/wasm-bindgen/wasm-bindgen. The generated
  JavaScript glue `dist/ladder/tda_ladder.js` and `.d.ts` are its output.
- **once_cell** 1.21.4, **cfg-if** 1.0.5 — MIT OR Apache-2.0.
- **The Rust standard library** (`core`, `alloc`, `std`) — MIT OR Apache-2.0.

Build-time only (proc macros, not in the `.wasm`): wasm-bindgen-macro,
wasm-bindgen-macro-support, syn, quote, proc-macro2, unicode-ident, bumpalo,
rustversion — all MIT OR Apache-2.0 (unicode-ident also Unicode-3.0).

## Not vendored: commutative ladder reference implementations

- **commutazzio** (github.com/CommutativeGrid/commutazzio) — GPL-3.0, and it
  calls FZZ/fzzpy.
- **RuCPD** (bitbucket tda-homcloud/rucpd) — GPL-3.0-or-later, submodules FZZ.
- **FZZ / fzzpy** — academic research use only (see above).

None of them was read, installed or run for `ladder/`; the engine is written
from arXiv:2310.03649, arXiv:1404.7588, arXiv:2111.15058 and
arXiv:2204.11080, and its oracles are this package's own (dense linear
algebra, Hom dimensions, Ripser for the row diagrams).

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

## Rust core (`dist/rs`)

- **Own code:** `rust/tda-core` (Rips and cubical persistence) and
  `rust/tda-core-wasm` (bindings), MIT, part of this package. `tda-core` has no
  dependencies. Its algorithms are written from the papers cited in its
  module docs (Bauer's Ripser paper, Boissonnat–Pritam and Glisse–Pritam for
  edge collapse, union-find with Alexander duality for cubical complexes); no
  code from GPL, LGPL, AGPL or academic-only implementations (PHAT,
  CubicalRipser, giotto-ph, HomCloud, FZZ) was read or used. GUDHI, ripser.py
  and CubicalRipser are used only as black-box test oracles.
- **wasm-bindgen 0.2.128** — MIT OR Apache-2.0. Runtime support compiled into
  the `.wasm` and the generated JavaScript loader `dist/rs/tda_core_wasm.js`.
  Its runtime dependencies `cfg-if`, `once_cell` and `wasm-bindgen-shared` are
  MIT OR Apache-2.0; the procedural-macro crates (`wasm-bindgen-macro*`,
  `syn`, `quote`, `proc-macro2`, `unicode-ident`, `bumpalo`, `rustversion`)
  run at build time only and are not in the binary. Exact versions are pinned
  in `rust/Cargo.lock`. Source: https://github.com/wasm-bindgen/wasm-bindgen
- **Rust standard library** (`core`, `alloc`, `std`) — MIT OR Apache-2.0,
  linked into the `.wasm` by the Rust compiler (1.98.1).
- **binaryen `wasm-opt`** (Apache-2.0) optimizes the binary at build time; no
  binaryen code is embedded.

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
