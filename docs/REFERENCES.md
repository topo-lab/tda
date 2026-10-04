# References and provenance

This page collects every citation this repository actually makes: the
software `tda-wasm` compiles or vendors, the papers whose algorithms are
implemented from scratch in `src/geom` and `src/mapper`, and the external
tools used only to generate or check test fixtures (never shipped in the
`.wasm`). It exists so that a claim on the README's Features table, in
`WASM_HONESTY.md`, or in a source-file header can be traced back to its
source without re-reading the whole repository.

Nothing below is invented. Every entry is backed by a citation already
present in `README.md`, `THIRD_PARTY_LICENSES.md`, `WASM_HONESTY.md`,
`docs/*.md`, or a header comment under `src/`. Where the repository's own
citation is missing a title, venue, year, or identifier, that is noted
explicitly as `(reference incomplete in source: <where>)` rather than filled
in from outside knowledge.

Citation style: `Authors (Year). Title. Venue. Identifier.` Software-only
entries (no academic paper attached) give license, version/commit, and
source URL instead. Each part is sorted alphabetically by first author
surname (falling back to project name when a source has no listed author).

---

## (a) Software this package compiles or vendors

Full license texts and component-level detail live in
[`THIRD_PARTY_LICENSES.md`](../THIRD_PARTY_LICENSES.md); this section gives
the citation for each.

### Bauer, U. — Ripser

Bauer, U. (2021). *Ripser: efficient computation of Vietoris–Rips persistence
barcodes*. Journal of Applied and Computational Topology, 5, 391–423.

- **Not vendored since 2026-10-05.** Until then a copy (MIT plus the
  enhancement-grant clause of its `CONTRIBUTING.txt`; master
  `01add51ff64aaf40889483260cc5c3b7d0f2a1e7` with the
  `tight-representative-cycles` branch, `f5452008659775f4d8d7b57b60e3b11349b9bb90`,
  back-ported by hand) computed the representative cycles of
  `computeRipsPersistenceRipserWithRepresentatives*` (and, until the engine
  routing earlier that day, the pairs-only `computeRipsPersistenceRipser*`).
- **Source:** https://github.com/Ripser/ripser
- **Used for:** the paper is what the Rust core's Rips persistence and its
  representatives (`computeRipsPersistence*`,
  `computeRipsPersistenceWithRepresentatives*`) are written from:
  cohomology with clearing, implicit coboundaries, apparent and emergent
  pairs; the cocycles are its reduction columns. The cycles' exhaustive
  reduction is the idea of the `tight-representative-cycles` branch. See
  [`docs/RIPS_REPRESENTATIVES.md`](./RIPS_REPRESENTATIVES.md). The paper's
  cohomology order (youngest column first, clearing from below) is also what
  `persistence_diagram_cohomology` in `src/geom/twist_persistence.hpp` uses
  on explicit complexes (no Ripser code).

### de Silva, V., Morozov, D., Vejdemo-Johansson, M. — duality

de Silva, V., Morozov, D., Vejdemo-Johansson, M. (2011). *Dualities in
persistent (co)homology*. Inverse Problems, 27(12), 124003.

- **Used for:** the representative cycles of
  `computeRipsPersistenceWithRepresentatives*`: homology and cohomology have
  the same pairs, so the cohomology pass's death simplices are the only
  boundary columns the cycle pass reduces.

### Boost

- **License:** Boost Software License 1.0 (BSL-1.0)
- **Version:** not pinned in `THIRD_PARTY_LICENSES.md`
- **Source:** https://www.boost.org/
- **Used for:** header-only utilities pulled in via GUDHI. No standalone
  academic citation is given in the repository.

### Eigen — include path only, NOT compiled in

- **License:** Mozilla Public License 2.0 (MPL-2.0)
- **Source:** https://eigen.tuxfamily.org/
- **Status:** listed for completeness only. `scripts/build_ph.sh` passes the
  include path when Eigen is found, but no translation unit includes an
  Eigen header and no Eigen code reaches the shipped `.wasm`
  (`THIRD_PARTY_LICENSES.md`).

### Emscripten

- **License:** MIT
- **Version:** 4.0.15 (CI and maintainer toolchain)
- **Source:** https://emscripten.org/
- **Used for:** compiling the C++ sources to WebAssembly. Portions of its
  runtime are embedded in the shipped `.wasm`/`.mjs`:
  - **musl libc** — MIT — https://musl.libc.org/
  - **libc++** — Apache-2.0 WITH LLVM-exception
  - **libc++abi** — Apache-2.0 WITH LLVM-exception
  - **compiler-rt** — Apache-2.0 WITH LLVM-exception

### Kerber, M., Morozov, D., & Nigmetov, A. (2017) — Hera

Kerber, M., Morozov, D., & Nigmetov, A. (2017). *Geometry Helps to Compare
Persistence Diagrams*. ACM Journal of Experimental Algorithmics, 22, 1.4.

- **Status:** no longer vendored or compiled (removed 2026-10-05). Until then
  its BSD-3-Clause components (`afeff7fd1a0e16e371060dbda03bd6cec230ecd0`)
  computed `computeWassersteinDistance*` by an auction with a relative error
  bound. The exact Wasserstein and bottleneck distances that replaced it are
  ported from ot-wasm (`rust/tda-core/src/diagram`); the bottleneck search
  follows this paper's §3 (candidate values, augmenting paths over a k-d
  tree). Hera's values remain a test oracle only (ot-wasm's fixture).

### Lévy, B. — Geogram (Delaunay PSM)

- **License:** BSD-3-Clause
- **Pinned commit:** `0bcf18b30d828a6840cf573220f88d2fdcf18631`
- **Source:** https://github.com/BrunoLevy/geogram.psm.Delaunay
- **Copyright:** Bruno Levy
- **Used for:** `RegularWeightedDelaunay3d` / `RegularWeightedDelaunay2d`
  ("BPOW"/"BPOW2d") weighted regular triangulations and robust predicates,
  backing the weighted alpha complex and the k-fold cover mosaic.
- *(reference incomplete in source: `THIRD_PARTY_LICENSES.md` credits Geogram
  only to "Bruno Levy" via the GitHub source repository; no accompanying
  paper is cited anywhere in this repository, so none is given here beyond
  the software citation above.)*

### Maria, C., Boissonnat, J.-D., Glisse, M., & Yvinec, M. (2014) — GUDHI

Maria, C., Boissonnat, J.-D., Glisse, M., & Yvinec, M. (2014). *The Gudhi
Library: Simplicial Complexes and Persistent Homology*. Mathematical
Software – ICMS 2014, LNCS 8592, Springer.

- **License:** MIT ("Copyright (c) 2014-2019 The GUDHI developers.")
- **Version:** 3.11.0
- **Source:** https://gudhi.inria.fr/
- **Components used:** Simplex tree, Persistent cohomology, Rips complex,
  Bitmap cubical complex, Zigzag persistence, distance functions.
- **Algorithms transcribed (not linked), each citing its own GUDHI source
  header rather than an external paper:** the weak witness complex
  enumeration (`Witness_complex.h`, `Witness_complex/all_faces_in.h`,
  `Active_witness/Active_witness.h`, `Active_witness/Active_witness_iterator.h`)
  and farthest-point subsampling
  (`choose_n_farthest_points.h`) are reimplemented in `src/geom/` without
  GUDHI's CGAL-dependent `Euclidean_witness_complex` wrapper; the alpha
  complex's filtration algorithm is likewise reimplemented in `src/geom/`
  without CGAL; and the Čech value rule of `src/geom/cech_complex.hpp`
  (a simplex takes the enclosing ball of a facet that contains the omitted
  vertex, else its own) follows `MEB_filtration.h` (GUDHI 3.12,
  `assign_MEB_filtration`) on this package's own enclosing-ball code.
- **Zigzag component provenance (not original code in this package — noted
  here because it is the algorithm behind the default, GUDHI-native
  `computeZigzagPersistence` / `computeFilteredZigzagPersistence` backend):**
  Maria, C., & Oudot, S. Y. (2015). *Zigzag Persistence via Reflections and
  Transpositions*. SODA 2015, pp. 181–199. DOI 10.1137/1.9781611973730.14.
  `gudhi/zigzag_persistence.h` and `gudhi/filtered_zigzag_persistence.h` are
  by Clément Maria and Hannah Schreiber (`docs/ZIGZAG_BACKEND.md`).
- This package is an independent, unofficial WebAssembly build, not
  affiliated with or endorsed by the GUDHI team.

---

## (b) Algorithms implemented from papers in `src/geom` (and `src/mapper`)

One entry per README Features-table row backed by original code following a
published paper, sorted alphabetically by first author. Entries marked
**not implemented** are cited in the source only as background or deferred
future work — they are listed because the repository cites them, not because
the feature ships.

### Alvarado, E., Gupta, P., & Krishnamoorthy, B. — Box Filtration

Alvarado, E., Gupta, P., & Krishnamoorthy, B. *Box Filtration* (also
referenced in-repo as *"Any Dimension Polynomial Time Algorithm for
Multiparameter Persistent Homology"*).
[arXiv:2404.05859](https://arxiv.org/abs/2404.05859).

- **Feature:** Box Filtration (2D/3D, a nerve by Helly for boxes).
  `src/geom/box_filtration.hpp`.
- First public implementation: the paper's own reference repository
  (`github.com/pragup/Box-Filteration`) is deleted (404), so nothing was
  ported — written from the definitions (Def. 2.1, §2.1.1, Lemma 2.24).

### Bauer, U., & Edelsbrunner, H. (2017) — The Morse theory of Čech and Delaunay complexes

Bauer, U., & Edelsbrunner, H. (2017). *The Morse theory of Čech and Delaunay
complexes*. Transactions of the American Mathematical Society, 369(5),
3741–3762.

- **Feature:** Delaunay–Čech complex (`computeDelaunayCechComplex*`), and the
  Čech Pipeline and Handle for points in dimension 1 to 3.
  `src/geom/delaunay_cech.hpp`.
- Used for its theorem only: for a finite point set in general position the
  Čech, Delaunay–Čech and alpha filtrations have homotopy-equivalent sublevel
  sets, compatibly with the inclusions, so their persistence diagrams are the
  same. The construction is this package's own (the alpha builder's
  triangulation, the full Čech builder's value rule); degenerate input is
  covered by the triangulation's symbolic perturbation (`WASM_HONESTY.md`, row
  "Delaunay–Čech").

### Canova, Kališnik, Moser, Rieck, & Žegarac — Persistent Homology via Ellipsoids

Canova, Kališnik, Moser, Rieck, & Žegarac. *Persistent Homology via
Ellipsoids*. [arXiv:2408.11450](https://arxiv.org/abs/2408.11450).

- **Feature:** Ellipsoid Complex (Rips-type). `src/geom/ellipsoid_complex.hpp`.
- Flag complex (Rips-type), per the paper's own Def. 2.2 — not a nerve.
- *(reference incomplete in source: only surnames are given throughout the
  repository — `README.md`, `WASM_HONESTY.md`,
  `src/geom/ellipsoid_complex.hpp` — no given names, venue, or year beyond
  the arXiv identifier.)*

### Chen, C., & Kerber, M. — Persistent homology computation with a twist

Chen, C., & Kerber, M. *Persistent homology computation with a twist*.
EuroCG 2011.

- **Feature:** Zigzag Persistence, FastZigzag backend (`computeZigzagPersistenceFast`
  / `computeFilteredZigzagPersistenceFast`). The "twist" (clearing)
  optimization is used in `Reducer` in `src/geom/zigzag_fast.hpp`, and in
  the homology reduction of `src/geom/twist_persistence.hpp` (persistence of
  alpha complexes, simplex lists and every builder's complex).
- *(reference incomplete in source: cited only as "Chen and Kerber,
  'Persistent homology computation with a twist,' EuroCG 2011" —
  `src/geom/zigzag_fast.hpp:361` — no given names or identifier.)*

### Dey, T. K., & Hou, T. (2022) — Fast Computation of Zigzag Persistence

Dey, T. K., & Hou, T. (2022). *Fast Computation of Zigzag Persistence*. ESA
2022, LIPIcs vol. 244, 43:1–43:15. DOI 10.4230/LIPIcs.ESA.2022.43.
[arXiv:2204.11080](https://arxiv.org/abs/2204.11080). CC BY 4.0.

- **Feature:** Zigzag Persistence, FastZigzag backend. Clean-room
  implementation in `src/geom/zigzag_fast.hpp`: converts the zigzag to one
  ordinary filtration and reduces it over Z/2. No FastZigzag/FZZ source code
  was used (its own repository is not redistributable — see
  `THIRD_PARTY_LICENSES.md`); implemented from the CC BY 4.0 paper text only.
- **Feature:** the zigzag engine of the commutative-ladder module,
  `ladder/tda-ladder/src/zigzag.rs`: the same conversion ported from
  `src/geom/zigzag_fast.hpp` to Rust and extended to GF(p) by signed cone
  boundaries, reduced by persistent cohomology with clearing.

### Dey, T. K., Kim, W., & Mémoli, F. (2022) — Generalized rank invariants via zigzag persistence

Dey, T. K., Kim, W., & Mémoli, F. (2022). *Computing Generalized Rank
Invariants for 2-Parameter Persistence Modules via Zigzag Persistence and Its
Applications*. SoCG 2022. [arXiv:2111.15058](https://arxiv.org/abs/2111.15058).

- **Feature:** commutative ladders (`ladder/`, `docs/LADDER.md`): the
  multiplicity of the full interval of a zigzag module is the rank of its
  limit-to-colimit map (Def 2.5, Thm 2.6, after Chambers–Letscher), the fact
  every course function rests on; `repr::zigzag_rank` computes it densely for
  the oracles.

### de Silva, V., Morozov, D., & Vejdemo-Johansson, M. (2011) — Dualities in persistent (co)homology

de Silva, V., Morozov, D., & Vejdemo-Johansson, M. (2011). *Dualities in
persistent (co)homology*. Inverse Problems 27(12), 124003.
[arXiv:1107.5665](https://arxiv.org/abs/1107.5665).

- **Feature:** the commutative-ladder zigzag engine finds the persistence
  pairs of the cone filtration by reducing the anti-transposed coboundary
  matrix (the pairs equal those of homology); `ladder/tda-ladder/src/zigzag.rs`.
  The same duality lets `persistence_diagram_cohomology` in
  `src/geom/twist_persistence.hpp` return the homology reduction's pairs
  (used for flag skeletons).

### Escolar, E. G., & Hiraoka, Y. (2016) — Persistence modules on commutative ladders of finite type

Escolar, E. G., & Hiraoka, Y. (2016). *Persistence Modules on Commutative
Ladders of Finite Type*. Discrete & Computational Geometry 55, 100–157.
[arXiv:1404.7588](https://arxiv.org/abs/1404.7588).

- **Feature:** commutative ladders: CL(n) is representation-finite for
  `n ≤ 4` (Thm 3) with 76 indecomposables for CL(4) (Fig 17, the AR quiver);
  `ladder/tda-ladder/src/cl4.rs`.

### Edelsbrunner, H., & Osang, G. (2018) — The Multi-cover Persistence of Euclidean Balls

Edelsbrunner, H., & Osang, G. (2018). *The Multi-cover Persistence of
Euclidean Balls*. SoCG 2018, LIPIcs 99:34. Journal version: Discrete
Comput. Geom. 65 (2021), 1296–1313.

- **Feature:** k-Fold Cover Complex. `src/geom/kfold_cover.hpp`,
  `src/persistent_cohomology.cpp`.
- Source of the "Almost Nerve" lemma: `Del_k(X, r) ≅ Cover_k(X, r)` for every
  r, compatibly with the inclusions — the guarantee behind labeling this
  filtration exact multicover persistence.

### Edelsbrunner, H., & Osang, G. — A Simple Algorithm for Higher-order Delaunay Mosaics and Alpha Shapes

Edelsbrunner, H., & Osang, G. *A Simple Algorithm for Higher-order Delaunay
Mosaics and Alpha Shapes*. [arXiv:2011.03617](https://arxiv.org/abs/2011.03617).

- **Feature:** k-Fold Cover Complex (combinatorics: Algorithm 1, Theorem 5;
  radii: §6 Lemmas 6–7). `src/geom/kfold_cover.hpp`.
- Theorem 5 (level-by-level construction) is proved for unweighted points
  only; this is why `computeKFoldCoverComplex` rejects weighted input.
- *(reference incomplete in source: no year or venue is given for this
  arXiv preprint anywhere in the repository — only the identifier and the
  in-repo shorthand "EO'20".)*

### Escolar, E., & Hiraoka, Y. — optimal cycles via LP — **not implemented**

- **Feature:** cited only as background for Volume-optimal cycles, to
  distinguish LP-based optimal cycles from Obayashi's volume-optimal
  cycles (`docs/VOLUME_OPTIMAL_CYCLE.md`: "Background: Escolar–Hiraoka
  optimal cycles via LP (distinct from volume optimality)."). **Not
  implemented anywhere in this package.**
- *(reference incomplete in source: no title, venue, year, or identifier is
  given — `docs/VOLUME_OPTIMAL_CYCLE.md`, "Background" bullet.)*

### Giunti, Hill, & Ye — Minimal intersection radius for n growing, non-homogeneous ellipsoids in R^d

Giunti, Hill, & Ye. *Minimal intersection radius for n growing,
non-homogeneous ellipsoids in R^d*.
[arXiv:2606.01548](https://arxiv.org/abs/2606.01548).

- **Feature:** Ellipsoidal Čech Complex (a true nerve).
  `src/geom/ellipsoid_cech.hpp`.
- Per-simplex minimal intersection radius (Def. 2.1–2.2), the two-sided dual
  certificate (Eq. 4), Lemmas 2.8–2.11, Theorems 2.12–2.13 and 2.17,
  Proposition 2.18.
- *(reference incomplete in source: only surnames are given throughout —
  `README.md`, `WASM_HONESTY.md`, `src/geom/ellipsoid_cech.hpp`,
  `src/geom/ellipsoid_complex.hpp` — no given names or venue beyond the
  arXiv identifier.)*

### Hiraoka, Y., Nakashima, K., Obayashi, I., & Xu, C. (2023) — Refinement of Interval Approximations for Fully Commutative Quivers

Hiraoka, Y., Nakashima, K., Obayashi, I., & Xu, C. (2023). *Refinement of
Interval Approximations for Fully Commutative Quivers*.
[arXiv:2310.03649](https://arxiv.org/abs/2310.03649) (v2). CC BY 4.0.

- **Feature:** commutative ladders, `tda-wasm/ladder` (`ladder/`,
  `src/ladder.ts`, `docs/LADDER.md`): intervals (4.2), essential vertices
  (Def 3.3), the source-sink assignment (Ex 3.14, Ex 4.3), compressed
  multiplicities (Def 3.16), the interval approximation and its Möbius
  inversion (Def 3.25, Rem 3.26), δ̃ and the connected persistence diagram
  (Defs 4.5, 4.7), the CL(4) decomposition from course ranks (§4.1, App. A.3
  Alg 3), the thinning and clique models (§5.2, §5.3.1). Implemented from the
  paper; its authors' code (commutazzio, RuCPD — GPL-3, depending on FZZ) was
  not read, installed or run.

### Le Breton — Fast Cubical Persistent Homology on 2D and 3D Images via Union-Find, Pruning, and Lookup Tables

Le Breton. *Fast Cubical Persistent Homology on 2D and 3D Images via
Union-Find, Pruning, and Lookup Tables*.
[arXiv:2606.04801](https://arxiv.org/abs/2606.04801).

- **Feature:** Vertex Cubical Persistence (2D V-filtration), following the
  primal/planar-dual union-find observation of §§3.1 and 4.1: until
  2026-10-05 `src/geom/vertex_cubical_persistence.hpp`, since then the Rust
  core (`rust/tda-core/src/cubical`, which applies the same union-find with
  Alexander duality to the T-construction and to 3D volumes). Does not use the
  authors' source code or generated lookup-table artifacts.
- *(reference incomplete in source: only the surname "Le Breton" is given,
  no given name or venue beyond the arXiv identifier.)*

### Obayashi, I. (2018) — Volume Optimal Cycle

Obayashi, I. (2018). *Volume Optimal Cycle: Tightest representative cycle of
a generator on persistent homology*. SIAM Journal on Applied Algebra and
Geometry. [arXiv:1712.05103](https://arxiv.org/abs/1712.05103).

- **Feature:** Volume-optimal cycles (`computeVolumeOptimalCycle`,
  `computeVolumeOptimalCyclesMergeTree`). `src/geom/volume_optimal_cycle.hpp`.
- Shipped scope: §5 merge-tree / Alexander-duality path for (n−1)-homology
  on convex triangulations in Rⁿ only (Algorithm 3, Theorem 9). Clean-room —
  no HomCloud source was opened, translated, or ported (HomCloud is
  GPL-3.0-or-later). See [`docs/VOLUME_OPTIMAL_CYCLE.md`](./VOLUME_OPTIMAL_CYCLE.md).

### Obayashi, I. (2023) — Stable volumes for persistent homology — **not implemented**

Obayashi, I. (2023). *Stable volumes for persistent homology*.
[arXiv:2109.11711](https://arxiv.org/abs/2109.11711).

- Cited as a possible future extension of Volume-optimal cycles; explicitly
  **not implemented** (API mention / stub only —
  `docs/VOLUME_OPTIMAL_CYCLE.md`, `src/geom/volume_optimal_cycle.hpp`).

### Singh, G., Mémoli, F., & Carlsson, G. (2007) — Topological Methods for the Analysis of High Dimensional Data Sets

Singh, G., Mémoli, F., & Carlsson, G. (2007). *Topological Methods for the
Analysis of High Dimensional Data Sets and 3D Object Recognition*. Point
Based Graphics (Eurographics Symposium on Point-Based Graphics), 2007.

- **Feature:** Mapper (`computeMapper`, `src/mapper/`). MIT clean-room
  implementation of classic Mapper, specialized to a scalar lens and a
  clustered pull-back cover; no third-party code. See
  [`docs/MAPPER_INSTRUMENT.md`](./MAPPER_INSTRUMENT.md) and
  [`docs/MAPPER_RECORD.md`](./MAPPER_RECORD.md).

### Weng, Z., & Zhao, M. (2026) — Persistent homology via curvature-adaptive wing complexes

Weng, Z., & Zhao, M. (2026). *Persistent homology via curvature-adaptive
wing complexes*. AIMS Mathematics, 11(1), 785–809.
doi:[10.3934/math.2026034](https://doi.org/10.3934/math.2026034). CC BY 4.0.

- **Feature:** Wing Complex (2D, flag/Rips-type). `src/geom/wing_complex.hpp`.
- First public implementation — no reference code exists (the authors'
  construction lives in an unreleased fork of `a-zeg/ellipsoids`). 3D is
  open research and is not implemented.

### Welzl, E. — smallest enclosing ball — **reference incomplete in source**

- **Feature:** Čech Complex (`computeCechComplex`), min-enclosing-ball
  computations. `src/geom/spheres.hpp`, `src/geom/spheres_nd.hpp`,
  `src/geom/cech_complex.hpp`.
- *(reference incomplete in source: cited only by surname as "Welzl" /
  "Welzl's algorithm" — `src/geom/spheres.hpp:3`, `src/geom/spheres.hpp:198`,
  `src/geom/cech_complex.hpp:19` — no title, venue, year, or identifier is
  given anywhere in this repository.)*

---

## (c) Oracles used only in tests

Never vendored, linked, or shipped in the `.wasm`. Used out-of-tree to
generate committed fixture data or to check the WASM output in optional
live tests. Full provenance for each is in `THIRD_PARTY_LICENSES.md` and
`docs/VOLUME_OPTIMAL_CYCLE.md`.

### a-zeg/ellipsoids — no license

- **License:** none. No `LICENSE` file; the GitHub license API returns 404.
- **Pinned commit:** `d19c40cea6856c8434ba9fd98e1da5c1d5c0f217`
- **Source:** https://github.com/a-zeg/ellipsoids
- **Used for:** the reference implementation accompanying
  arXiv:2408.11450 (Canova, Kališnik, Moser, Rieck & Žegarac, above). Read
  for understanding and *run* out of tree by
  `test/native/gen_ellipsoid_fixture.py` to record oracle fixture numbers
  for the Rips-type ellipsoid complex. No code is copied or redistributed.

### CGAL ("the former CGAL-backed binary") — GPL

- **License:** GPL (the dD Triangulations package specifically — per
  README.md's License section: "Earlier releases (v0.1.x) were
  GPL-3.0-or-later because the binary statically linked CGAL's GPL dD
  Triangulations package.").
- **Used for:** a previous, since-removed CGAL-backed build was used to
  record the committed fixtures that the alpha, Čech, bottleneck-distance,
  farthest-point-subsampling, and weak-witness-complex paths are still
  differential-tested against (`WASM_HONESTY.md` — "Geometry provenance",
  "Witness"). No CGAL header is compiled into the current package or WASM
  binary (`grep -ri cgal src/` finds only comments).
- *(reference incomplete in source: the repository names this only as "the
  former CGAL-backed binary" — no CGAL version or academic citation is
  given anywhere in `README.md` or `WASM_HONESTY.md`.)*

### geoo89/rhomboidtiling — MIT (CGAL-bound at link time)

- **License:** MIT, but requires CGAL to build (hence GPL/LGPL at link
  time); not built as part of this package.
- **Source:** https://github.com/geoo89/rhomboidtiling
- **Used for:** the reference implementation of the rhomboid bifiltration
  of Corbet, Kerber, Lesnick, & Osang, used by
  `test/native/gen_kfold_fixture.py` as an out-of-tree oracle generator to
  produce `test/native/kfold_fixture.txt` for the k-fold cover complex.
  `src/geom/kfold_cover.hpp` was written from the Edelsbrunner–Osang papers
  above, not from this reference implementation's source; only the
  generated numerical fixture data is committed.
- *(reference incomplete in source: the underlying paper is cited only as
  "Corbet–Kerber–Lesnick–Osang's rhomboid bifiltration" —
  `THIRD_PARTY_LICENSES.md` — with no title, venue, year, or identifier.)*

### HomCloud — GPL-3.0-or-later

- **License:** GPL-3.0-or-later ("This software (HomCloud) is distributed
  under GPL version 3, or any later version" — its own `LICENSE`).
- **Source:** https://homcloud.dev/ (license: https://homcloud.dev/LICENSE)
- **Used for:** an external oracle for volume-optimal-cycle fixtures only.
  `scripts/generate_homcloud_volume_fixtures.py` runs HomCloud out of tree
  and commits its numeric output (birth, death, degree, boundary vertex
  indices) under `test/fixtures/homcloud_volume_optimal/`; always-on Node
  tests compare against those committed fixtures (no HomCloud required at
  test time), and optional live tests skip when HomCloud is not installed.
  No HomCloud source is copied, translated, or ported. See
  [`docs/VOLUME_OPTIMAL_CYCLE.md`](./VOLUME_OPTIMAL_CYCLE.md).
- *(reference incomplete in source: no HomCloud version or academic paper
  is cited anywhere in this repository — only the license URL and project
  homepage.)*

### Python GUDHI (PyPI `gudhi` 3.12.0) — MIT

- **License:** MIT (same project as the GUDHI C++ headers, above).
- **Version:** 3.12.0
- **Used for:** `test/ground_truth.json` was recorded with Python GUDHI
  3.12.0, distinct from the GUDHI 3.11.0 C++ headers this package compiles
  against. `test/fixtures/delaunay_cech/gudhi_oracle.json` records
  `DelaunayCechComplex` diagrams (precision `exact` and `fast`;
  `scripts/generate_delaunay_cech_oracle.py`), the external check of the
  Delaunay–Čech complex; that Python module is GPL v3 (CGAL), used out of
  tree only (`THIRD_PARTY_LICENSES.md`). `WASM_HONESTY.md` is explicit that CI's GUDHI 3.11.0 headers are
  "not claimed to match" the Python 3.12.0 ground truth, and that
  `src/geom/` results are validated against the former CGAL-backed binary,
  not against Python GUDHI.

### t-uda/ellphi 0.1.2 — MIT

- **License:** MIT (Copyright (c) 2025 Tomoki Uda).
- **Evaluated at:** commit `303f7966e1749b5bd36fb0906b68049fb08d6aaa`
  (release 0.1.2); fixture generation uses the PyPI build of the same
  version.
- **Source:** https://github.com/t-uda/ellphi
- **Used for:** an independent n-dimensional ellipse/ellipsoid tangency
  solver, evaluated for vendoring and **not vendored** (integration-cost
  reasons, not a licensing or quality issue — see
  `THIRD_PARTY_LICENSES.md`). Installed from PyPI into a throwaway
  virtualenv and called from `test/native/gen_ellipsoid_fixture.py` as an
  independent numerical oracle for the ellipsoidal Čech complex (agrees to
  1.4e-13 relative over 2232 edges). Not a build, test, or runtime
  dependency of the shipped package.

---

## Not covered here

Software the repository explicitly evaluated and **rejected** for vendoring,
and that was never run, built, or used to generate any fixture data —
`shill1729/ellph` (no license; not built, not consulted for numbers),
Dionysus 2 (modified BSD; read as prior art only, no fixture or oracle use),
and FZZ/FastZigzag's own reference code (no license; "please do not
redistribute"; not read) — is documented in
[`THIRD_PARTY_LICENSES.md`](../THIRD_PARTY_LICENSES.md) but is intentionally
omitted from this page, since it was neither compiled/vendored (part a), nor
the source of an implemented algorithm (part b), nor used to produce any
oracle data (part c).
