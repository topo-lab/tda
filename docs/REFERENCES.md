# References and provenance

This page collects every citation this repository actually makes: the
software `@topolab/tda-wasm` compiles or vendors, the papers whose
algorithms are implemented in `src/geom`, `rust/`, `ladder/` and `src/mapper`,
and the external tools used only to generate or check test fixtures (never
shipped in the `.wasm`). It exists so that a claim on the README's Features table, in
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

## (a) Software this package compiles or vendors, or did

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
  representatives (`ripsPersistence`, with and without `representatives`)
  are written from:
  cohomology with clearing, implicit coboundaries, apparent and emergent
  pairs; the cocycles are its reduction columns. The cycles' exhaustive
  reduction is the idea of the `tight-representative-cycles` branch. See
  [`docs/RIPS_REPRESENTATIVES.md`](./RIPS_REPRESENTATIVES.md). The paper's
  cohomology order (youngest column first, clearing from below) is also what
  `persistence_diagram_cohomology` in the Rust reducer
  (`rust/tda-core/src/persistence`) and the C++ reducer it was ported from
  (`archive/cpp:test/native/twist_persistence.hpp`, `src/geom/` until 2026-10-11) use on
  explicit complexes and zigzag cones (no Ripser code).

### de Silva, V., Morozov, D., Vejdemo-Johansson, M. — duality

de Silva, V., Morozov, D., Vejdemo-Johansson, M. (2011). *Dualities in
persistent (co)homology*. Inverse Problems, 27(12), 124003.

- **Used for:** the representative cycles of `ripsPersistence`
  (`representatives: { kind: 'cycles' }`): homology and cohomology have
  the same pairs, so the cohomology pass's death simplices are the only
  boundary columns the cycle pass reduces.

### Boost and Eigen — no longer used

Boost (BSL-1.0) came in as header-only utilities with GUDHI's headers and
left with them on 2026-10-05; Eigen (MPL-2.0) was on the include path without
any header being included and is no longer looked for. Neither reaches the
shipped `.wasm` (`THIRD_PARTY_LICENSES.md`).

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
  computed the Wasserstein distance by an auction with a relative error
  bound. The exact Wasserstein and bottleneck distances that replaced it were
  ported from ot-wasm that day; since 0.3.0 `diagramWasserstein` and
  `diagramBottleneck` run ot-wasm's ot-core code itself, its files copied
  verbatim into `rust/ot-diagram` (`UPSTREAM.json` records the ot-wasm commit
  and each file's SHA-256; `scripts/sync-ot-diagram.mjs --check` checks the
  copies), the same code as `@topolab/ot-wasm`'s. The network simplex pivot
  of the Wasserstein distance is derived from LEMON (below); the bottleneck
  search follows this paper's §3 (candidate values, augmenting paths over a
  k-d tree). Hera's values remain a test oracle only (ot-wasm's fixture,
  `test/fixtures/diagram_distances/persistence.json`, checked by
  `rust/ot-diagram/tests/diagram_distances.rs`).

### LEMON (EGRES) — network simplex

LEMON 1.3.1, a C++ graph and optimization library of the Egerváry Research
Group on Combinatorial Optimization (EGRES), https://lemon.cs.elte.hu/.

- **License:** Boost Software License 1.0 ("Copyright (C) 2003-2013 Egervary
  Jeno Kombinatorikus Optimalizalasi Kutatocsoport")
- **Used for:** the network simplex pivot of the exact Wasserstein distance,
  `rust/ot-diagram/src/emd.rs`, a Rust translation of parts of
  `lemon/network_simplex.h` (class `NetworkSimplex`); the file is ot-wasm's
  `crates/ot-core/src/emd.rs`, copied verbatim. The functions it follows,
  the notice and the licence text are in `THIRD_PARTY_LICENSES.md`.

### Lévy, B. — Geogram (Delaunay PSM) — conventions ported; vendored until 2026-10-15

- **License:** BSD-3-Clause
- **Pinned commit:** `0bcf18b30d828a6840cf573220f88d2fdcf18631`
- **Source:** https://github.com/BrunoLevy/geogram.psm.Delaunay
- **Copyright:** the compiled sources carry "Copyright (c) 2000-2022 Inria";
  the PSM repository's `LICENSE` reads "Copyright (c) 2022, Bruno Levy". Both
  notices are in `THIRD_PARTY_LICENSES.md`.
- **Used for:** until 2026-10-15 its `RegularWeightedDelaunay3d` /
  `RegularWeightedDelaunay2d` ("BPOW"/"BPOW2d") weighted regular
  triangulations, robust predicates and expansion arithmetic backed the
  weighted alpha, Delaunay–Čech and k-fold complexes. The Rust code that
  replaced them (`rust/tda-core/src/triangulation`) follows its conventions
  (`THIRD_PARTY_LICENSES.md`); no Geogram code is compiled or shipped.
- *(reference incomplete in source: no accompanying paper is cited anywhere
  in this repository, so none is given here beyond the software citation
  above.)*

### Maria, C., Boissonnat, J.-D., Glisse, M., & Yvinec, M. (2014) — GUDHI — **no longer compiled in; one ported file**

Maria, C., Boissonnat, J.-D., Glisse, M., & Yvinec, M. (2014). *The Gudhi
Library: Simplicial Complexes and Persistent Homology*. Mathematical
Software – ICMS 2014, LNCS 8592, Springer.

- **License:** MIT ("Copyright (c) 2014-2019 The GUDHI developers.")
- **Version:** 3.11.0 (C++ headers; Python 3.12.0, part (c))
- **Source:** https://gudhi.inria.fr/
- **Until 2026-10-05 compiled in:** Simplex tree, Persistent cohomology,
  Bitmap cubical complex, Zigzag persistence (and the Rips complex and
  distance functions before the flat API of the same day); the weak witness
  enumeration (`Witness_complex.h`, `Witness_complex/all_faces_in.h`,
  `Active_witness/Active_witness.h`,
  `Active_witness/Active_witness_iterator.h`), farthest-point subsampling
  (`choose_n_farthest_points.h`) and the dimension-0 union-find of
  `Persistent_cohomology.h` were transcribed into `src/geom/`, and the
  lower-star propagation of `Bitmap_cubical_complex_base.h` into
  `rust/tda-core/src/complex/cubical.rs`.
- **Since then:** one piece is still in the package: farthest-point
  subsampling, `rust/tda-core/src/geometry/sampling.rs` (C++ until
  2026-10-15), an edited port of
  `choose_n_farthest_points` (MIT, Copyright (C) 2016 Inria; the notice is in
  the file and in `THIRD_PARTY_LICENSES.md`), with an exact tie to the
  smallest index (Gonzalez 1985) since 2026-10-05. The enclosing-ball value
  rule of `rust/tda-core/src/geometry/cech.rs` is the rule of GUDHI's
  `MEB_filtration.h` (`assign_MEB_filtration`), restated from the definition
  with Welzl 1991 and implemented on this package's own code. The rest are
  this package's own code, written from the papers in part (b): de Silva and
  Carlsson 2004 with Boissonnat, Guibas and Oudot 2009 (witness; its face
  check `facets_present` keeps the design of `all_faces_in`), Edelsbrunner
  and Harer 2010 (the elder rule), Kaczynski, Mischaikow and Mrozek 2004
  (cubical boundary), Dey and Hou 2022 (zigzag); the cubical lower-star
  transcription was deleted. The alpha complex's filtration algorithm
  (Edelsbrunner) was reimplemented without CGAL before, from the same
  function GUDHI computes. GUDHI is otherwise a test oracle (part (c)).
- **Zigzag provenance before 2026-10-05** (the algorithm behind the
  GUDHI-native zigzag backend, removed that day): Maria, C., & Oudot, S. Y. (2015). *Zigzag Persistence via
  Reflections and Transpositions*. SODA 2015, pp. 181–199. DOI
  10.1137/1.9781611973730.14. `gudhi/zigzag_persistence.h` and
  `gudhi/filtered_zigzag_persistence.h` are by Clément Maria and Hannah
  Schreiber (`docs/ZIGZAG_BACKEND.md`).
- This package is independent of the GUDHI project, not affiliated with or
  endorsed by the GUDHI team.

---

## (b) Algorithms implemented from papers in `src/geom` (and `src/mapper`)

One entry per README Features-table row backed by this package's code
following a published paper, sorted alphabetically by first author (where
the code derives from another implementation, the entry says so). Entries
marked **not implemented** are cited in the source only as background or
deferred future work — they are listed because the repository cites them, not
because the feature ships.

### Alvarado, E., Gupta, P., & Krishnamoorthy, B. — Box Filtration

Alvarado, E., Gupta, P., & Krishnamoorthy, B. *Box Filtration* (also
referenced in-repo as *"Any Dimension Polynomial Time Algorithm for
Multiparameter Persistent Homology"*).
[arXiv:2404.05859](https://arxiv.org/abs/2404.05859).

- **Feature:** Box Filtration (2D/3D, a nerve by Helly for boxes).
  `rust/tda-core/src/boxes.rs` (a port of `archive/cpp:test/native/box_filtration.hpp`,
  then the test oracle in test/native, now `archive/cpp:test/native/box_filtration.hpp`).
- Written from the definitions (Def. 2.1, §2.1.1, Lemma 2.24): the paper's
  own reference repository (`github.com/pragup/Box-Filteration`) returned 404
  when checked on 2026-09-01, so nothing was ported.

### Bauer, U., & Edelsbrunner, H. (2017) — The Morse theory of Čech and Delaunay complexes

Bauer, U., & Edelsbrunner, H. (2017). *The Morse theory of Čech and Delaunay
complexes*. Transactions of the American Mathematical Society, 369(5),
3741–3762.

- **Feature:** Delaunay–Čech complex (`delaunayCechComplex`), and
  `cechPersistence` for points in dimension 1 to 3.
  `rust/tda-core/src/alpha/delaunay_cech.rs` (until 2026-10-15
  `archive/cpp:test/native/delaunay_cech.hpp`, then the native tests' oracle, now on the branch `archive/cpp`).
- Used for its theorem only: for a finite point set in general position the
  Čech, Delaunay–Čech and alpha filtrations have homotopy-equivalent sublevel
  sets, compatibly with the inclusions, so their persistence diagrams are the
  same. The construction is this package's own (the alpha builder's
  triangulation, the full Čech builder's value rule); degenerate input is
  covered by the triangulation's symbolic perturbation (`WASM_HONESTY.md`, row
  "Delaunay–Čech").

### Biswas, R., Cultrera di Montesano, S., Draganov, O., Edelsbrunner, H., & Saghafian, M. — Chromatic Alpha Complexes

Biswas, R., Cultrera di Montesano, S., Draganov, O., Edelsbrunner, H., &
Saghafian, M. *Chromatic Alpha Complexes*.
[arXiv:2212.03128](https://arxiv.org/abs/2212.03128) (v4).

- **Feature:** Coupled Alpha Complex (2D), for its theorems only: Lemmas
  3.4–3.5 and Theorem 3.8, the nerve and homotopy statements for the
  sub-complex/complex inclusions that `docs/COUPLED_ALPHA_2D.md` relies on.
  No construction from this paper is implemented.
- Its authors' package `chromatic_tda` (AGPL-3.0-or-later) was not installed
  or run. One file of it, the 97-line public wrapper
  `chromatic_tda/entities/chromatic_alpha_complex.py` (a constructor and the
  docstring of its sub-complex selectors; no geometry), was read while the
  research plan that asked for this builder was written, to learn which
  selector names the survivor sub-complex. No code from it is in this
  repository.

### Canova, Kališnik, Moser, Rieck, & Žegarac — Persistent Homology via Ellipsoids

Canova, Kališnik, Moser, Rieck, & Žegarac. *Persistent Homology via
Ellipsoids*. [arXiv:2408.11450](https://arxiv.org/abs/2408.11450).

- **Feature:** Ellipsoid Complex (Rips-type). `rust/tda-core/src/ellipsoid` (a
  port of `archive/cpp:test/native/ellipsoid_complex.hpp`, then the test oracle in
  test/native, now `archive/cpp:test/native/ellipsoid_complex.hpp`).
- Flag complex (Rips-type), per the paper's own Def. 2.2 — not a nerve.
- *(reference incomplete in source: only surnames are given throughout the
  repository — `README.md`, `WASM_HONESTY.md`,
  `archive/cpp:test/native/ellipsoid_complex.hpp` — no given names, venue, or year beyond
  the arXiv identifier.)*

### Chen, C., & Kerber, M. — Persistent homology computation with a twist

Chen, C., & Kerber, M. *Persistent homology computation with a twist*.
EuroCG 2011.

- **Feature:** the homology reduction of the C++ reducer
  (`archive/cpp:test/native/twist_persistence.hpp`; from 2026-10-11 the native tests'
  oracle, now `archive/cpp:test/native/twist_persistence.hpp`) and of its
  Rust port (`rust/tda-core/src/persistence`), which since 2026-10-11
  reduces everything in the module the C++ one did (persistence of alpha
  complexes, simplex lists, every builder's complex, cubical grids of 1 or 4
  and more axes and the raw pair exports; zigzag's cones since the same day,
  by cohomology). Until
  2026-10-05 also the `Reducer` of `archive/cpp:test/native/zigzag_fast.hpp` (the opt-in
  `*Fast` zigzag methods, removed that day); the zigzag engine now reduces by
  cohomology.
- Cited in full (Chao Chen and Michael Kerber, 27th European Workshop on
  Computational Geometry, 2011, pp. 197–200) in
  `rust/tda-core/src/persistence/mod.rs` and
  `archive/cpp:test/native/twist_persistence.hpp`; no DOI or arXiv identifier.

### de Silva, V., & Carlsson, G. (2004) — Topological estimation using witness complexes

de Silva, V., & Carlsson, G. (2004). *Topological estimation using witness
complexes*. Symposium on Point-Based Graphics 2004.

- **Feature:** Euclidean Witness Complex (`witnessComplex`):
  the weak witness relation, written from this definition in
  `rust/tda-core/src/geometry/witness.rs` (C++ from 2026-10-05 to
  2026-10-15, then ported to Rust bit for bit; a transcription of
  GUDHI's enumeration before). The relaxation is that of Boissonnat, Guibas
  and Oudot (2009), on squared distances: J.-D. Boissonnat, L. J. Guibas and
  S. Y. Oudot, *Manifold reconstruction in arbitrary dimensions using witness
  complexes*, Discrete Comput. Geom. 42, 2009.

### Dey, T. K., & Hou, T. (2022) — Fast Computation of Zigzag Persistence

Dey, T. K., & Hou, T. (2022). *Fast Computation of Zigzag Persistence*. ESA
2022, LIPIcs vol. 244, 43:1–43:15. DOI 10.4230/LIPIcs.ESA.2022.43.
[arXiv:2204.11080](https://arxiv.org/abs/2204.11080). CC BY 4.0.

- **Feature:** Zigzag Persistence (`zigzagPersistence`), the only zigzag
  engine since 2026-10-05 (before that day the opt-in `*Fast` methods, removed
  then). Implemented in C++ in `archive/cpp:test/native/zigzag_fast.hpp`, and since
  2026-10-11 in Rust in `rust/tda-core/src/zigzag.rs`, a port of that C++
  (the same bars, order and error texts; the C++ was the native tests'
  oracle until 2026-10-16, now `archive/cpp:test/native/zigzag_fast.hpp`): converts the
  zigzag to one ordinary filtration and reduces it over Z/2 by persistent
  cohomology. Written from the CC BY 4.0 paper, after reading
  Dionysus 2's `zigzag-cone.h` (BSD-3) as prior art; the read-back follows
  its value convention, and no code is copied. No FastZigzag/FZZ source code
  was used (its own repository is not redistributable — see
  `THIRD_PARTY_LICENSES.md`); the Rust port was written from this package's
  C++ alone.
- **Feature:** the zigzag engine of the commutative-ladder module,
  `ladder/tda-ladder/src/zigzag.rs`: the same conversion ported from
  `archive/cpp:test/native/zigzag_fast.hpp` to Rust and extended to GF(p) by signed cone
  boundaries, reduced by persistent cohomology with clearing. It is a
  separate port from the main module's (its own crate and binary, GF(p),
  one homology dimension per call).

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
  The same duality lets `persistence_diagram_cohomology` in the Rust
  reducer (`rust/tda-core/src/persistence`) and the C++ one it was ported
  from (`archive/cpp:test/native/twist_persistence.hpp`) return the homology
  reduction's pairs (used for flag skeletons and zigzag's cones).

### Edelsbrunner, H., & Harer, J. (2010) — the elder rule

Edelsbrunner, H., & Harer, J. (2010). *Computational Topology: An
Introduction*. AMS, section VII.1.

- **Feature:** dimension 0 of the Rust reducer
  (`rust/tda-core/src/persistence`, every persistence computation in the
  module that goes through it, zigzag's cones included) and of the C++ one
  it was ported from (`archive/cpp:test/native/twist_persistence.hpp`): union-find with the
  elder rule along the documented order, written from this definition since
  2026-10-05 (a transcription of GUDHI's union-find before). The pairing it
  reproduces is that of the index filtration: H. Edelsbrunner, D. Letscher and
  A. Zomorodian, *Topological persistence and simplification*, Discrete
  Comput. Geom. 28, 2002; A. Zomorodian and G. Carlsson, *Computing persistent
  homology*, Discrete Comput. Geom. 33, 2005, for an arbitrary field.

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

- **Feature:** k-Fold Cover Complex. `rust/tda-core/src/kfold` (until
  2026-10-15 `archive/cpp:test/native/kfold_cover.hpp`, now the test oracle).
- Source of the "Almost Nerve" lemma: `Del_k(X, r) ≅ Cover_k(X, r)` for every
  r, compatibly with the inclusions — the guarantee behind labeling this
  filtration exact multicover persistence.

### Edelsbrunner, H., & Osang, G. — A Simple Algorithm for Higher-order Delaunay Mosaics and Alpha Shapes

Edelsbrunner, H., & Osang, G. *A Simple Algorithm for Higher-order Delaunay
Mosaics and Alpha Shapes*. [arXiv:2011.03617](https://arxiv.org/abs/2011.03617).

- **Feature:** k-Fold Cover Complex (combinatorics: Algorithm 1, Theorem 5;
  radii: §6 Lemmas 6–7). `rust/tda-core/src/kfold`.
- Theorem 5 (level-by-level construction) is proved for unweighted points
  only; this is why `kFoldCoverComplex` and `kFoldCoverPersistence` take
  unweighted points (they have no `weights` option).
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
  `rust/tda-core/src/ellipsoid/cech.rs` (a port of `archive/cpp:test/native/ellipsoid_cech.hpp`,
  then the test oracle in test/native, now
  `archive/cpp:test/native/ellipsoid_cech.hpp`).
- Per-simplex minimal intersection radius (Def. 2.1–2.2), the two-sided dual
  certificate (Eq. 4), Lemmas 2.8–2.11, Theorems 2.12–2.13 and 2.17,
  Proposition 2.18.
- *(reference incomplete in source: only surnames are given throughout —
  `README.md`, `WASM_HONESTY.md`, `archive/cpp:test/native/ellipsoid_cech.hpp`,
  `archive/cpp:test/native/ellipsoid_complex.hpp` — no given names or venue beyond the
  arXiv identifier.)*

### Gonzalez, T. F. (1985) — farthest-point sampling

Gonzalez, T. F. (1985). *Clustering to minimize the maximum intercluster
distance*. Theoretical Computer Science 38.

- **Feature:** the landmarks of the Euclidean witness complex,
  `rust/tda-core/src/geometry/sampling.rs`: the greedy permutation seeded at index 0. The
  code is an edited port of GUDHI 3.11.0's `choose_n_farthest_points` (MIT,
  see GUDHI in part (a)); since 2026-10-05 an exact tie goes to the smallest
  index, where GUDHI's slot order decided it.

### Hiraoka, Y., Nakashima, K., Obayashi, I., & Xu, C. (2023) — Refinement of Interval Approximations for Fully Commutative Quivers

Hiraoka, Y., Nakashima, K., Obayashi, I., & Xu, C. (2023). *Refinement of
Interval Approximations for Fully Commutative Quivers*.
[arXiv:2310.03649](https://arxiv.org/abs/2310.03649) (v2). CC BY 4.0.

- **Feature:** commutative ladders, `@topolab/tda-wasm/ladder` (`ladder/`,
  `src/ladder.ts`, `docs/LADDER.md`): intervals (4.2), essential vertices
  (Def 3.3), the source-sink assignment (Ex 3.14, Ex 4.3), compressed
  multiplicities (Def 3.16), the interval approximation and its Möbius
  inversion (Def 3.25, Rem 3.26), δ̃ and the connected persistence diagram
  (Defs 4.5, 4.7), the CL(4) decomposition from course ranks (§4.1, App. A.3
  Alg 3), the thinning and clique models (§5.2, §5.3.1). Implemented from the
  paper; its authors' code (commutazzio, whose licence statements disagree
  between MIT and GPL-3.0; RuCPD, GPL-3; both depending on FZZ) was not
  installed or run, and its source was not read, while the engine was
  written (commutazzio's README and LICENSE were read, for licence facts).
  None of it is included or a dependency. commutazzio's CL(4) decomposition
  is compared with the engine's in `benchmarks/ladder_decomposition/`, with
  fzzpy and FZZ not installed.

### Kaczynski, T., Mischaikow, K., & Mrozek, M. (2004) — Computational Homology

Kaczynski, T., Mischaikow, K., & Mrozek, M. (2004). *Computational
Homology*. Springer, section 2.2.

- **Feature:** the cubical boundary with its signs, for the persistence of
  cubical grids of 1 or 4 and more axes on the Rust core's cells
  (`CubicalCellsView` in historical `src/persistent_cohomology.cpp`, since 2026-10-05;
  GUDHI's bitmap complex before).

### Le Breton — Fast Cubical Persistent Homology on 2D and 3D Images via Union-Find, Pruning, and Lookup Tables

Le Breton. *Fast Cubical Persistent Homology on 2D and 3D Images via
Union-Find, Pruning, and Lookup Tables*.
[arXiv:2606.04801](https://arxiv.org/abs/2606.04801).

- **Feature:** Vertex Cubical Persistence (2D V-filtration), following the
  primal/planar-dual union-find observation of §§3.1 and 4.1: until
  2026-10-05 historical `src/geom/vertex_cubical_persistence.hpp`, since then the Rust
  core (`rust/tda-core/src/cubical`, which applies the same union-find with
  Alexander duality to the T-construction and to 3D volumes). Does not use the
  authors' source code or generated lookup-table artifacts.
- *(reference incomplete in source: only the surname "Le Breton" is given,
  no given name or venue beyond the arXiv identifier.)*

### Obayashi, I. (2018) — Volume Optimal Cycle

Obayashi, I. (2018). *Volume Optimal Cycle: Tightest representative cycle of
a generator on persistent homology*. SIAM Journal on Applied Algebra and
Geometry. [arXiv:1712.05103](https://arxiv.org/abs/1712.05103).

- **Feature:** Volume-optimal cycles (`volumeOptimalCycles`).
  `rust/tda-core/src/voc` (until 2026-10-15 `archive/cpp:test/native/volume_optimal_cycle.hpp`).
- Shipped scope: §5 merge-tree / Alexander-duality path for (n−1)-homology
  on convex triangulations in Rⁿ only (Algorithm 3, Theorem 9). Clean-room —
  no HomCloud source was opened, translated, or ported (HomCloud is
  GPL-3.0-or-later). See [`docs/VOLUME_OPTIMAL_CYCLE.md`](./VOLUME_OPTIMAL_CYCLE.md).

### Obayashi, I. (2023) — Stable volumes for persistent homology — **not implemented**

Obayashi, I. (2023). *Stable volumes for persistent homology*.
[arXiv:2109.11711](https://arxiv.org/abs/2109.11711).

- Cited as a possible future extension of Volume-optimal cycles; explicitly
  **not implemented** (API mention / stub only —
  `docs/VOLUME_OPTIMAL_CYCLE.md`, `rust/tda-core/src/voc`).

### Reani, Y., & Bobrowski, O. (2021) — A Coupled Alpha Complex

Reani, Y., & Bobrowski, O. (2021). *A Coupled Alpha Complex*.
[arXiv:2105.08113](https://arxiv.org/abs/2105.08113).

- **Feature:** Coupled Alpha Complex (2D), `coupledAlphaComplex`.
  `rust/tda-core/src/coupled_alpha` (the C++ original, a test oracle from
  2026-10-15 to 2026-10-16: `archive/cpp:test/native/coupled_alpha_2d.hpp`), `docs/COUPLED_ALPHA_2D.md`.
- Implemented from Definition 3.1 and the radius function of §4.2, Eq. (7):
  each point's closed ball cut by its own colour's Voronoi cell, a simplex
  born at the smallest radius at which its cells meet. The paper's scalable
  lifted-Delaunay algorithm is not implemented; the builder enumerates every
  candidate minimizer of the planar convex problem instead, bounded to 24
  points. No implementation of the paper was installed, run or read.

### Singh, G., Mémoli, F., & Carlsson, G. (2007) — Topological Methods for the Analysis of High Dimensional Data Sets

Singh, G., Mémoli, F., & Carlsson, G. (2007). *Topological Methods for the
Analysis of High Dimensional Data Sets and 3D Object Recognition*. Point
Based Graphics (Eurographics Symposium on Point-Based Graphics), 2007.

- **Feature:** Mapper (`mapper` from `@topolab/tda-wasm/mapper`,
  `src/mapper/`). MIT clean-room implementation of classic Mapper,
  specialized to a scalar lens and a clustered pull-back cover; no
  third-party code. See
  [`docs/MAPPER_INSTRUMENT.md`](./MAPPER_INSTRUMENT.md) and
  [`docs/MAPPER_RECORD.md`](./MAPPER_RECORD.md).

### Weng, Z., & Zhao, M. (2026) — Persistent homology via curvature-adaptive wing complexes

Weng, Z., & Zhao, M. (2026). *Persistent homology via curvature-adaptive
wing complexes*. AIMS Mathematics, 11(1), 785–809.
doi:[10.3934/math.2026034](https://doi.org/10.3934/math.2026034). CC BY 4.0.

- **Feature:** Wing Complex (2D, flag/Rips-type). `rust/tda-core/src/wing`
  (a port of `archive/cpp:test/native/wing_complex.hpp`, until 2026-10-15
  `archive/cpp:test/native/wing_complex.hpp`).
- Written from the paper; no reference code was available on 2026-08-31 (the
  authors' construction lives in an unreleased fork of `a-zeg/ellipsoids`).
  3D is open research and is not implemented.

### Welzl, E. (1991) — smallest enclosing ball

Welzl, E. (1991). *Smallest enclosing disks (balls and ellipsoids)*. New
Results and New Trends in Computer Science, LNCS 555.

- **Feature:** Čech Complex (`cechComplex`), min-enclosing-ball
  computations. `rust/tda-core/src/geometry/power_sphere.rs`,
  `rust/tda-core/src/geometry/ball.rs`, `rust/tda-core/src/geometry/cech.rs`
  (the C++ `archive/cpp:test/native/spheres.hpp`, `archive/cpp:test/native/spheres_nd.hpp` and `archive/cpp:test/native/cech_complex.hpp` until
  2026-10-15). The lemma behind the algorithm (a point
  outside the smallest ball of the others lies on the boundary of the
  smallest ball of all) also justifies the Čech value rule of
  `simplex_ball` (the rule of GUDHI's `MEB_filtration.h`), stated from the
  definition in the C++ header since 2026-10-05 and in
  `rust/tda-core/src/geometry/cech.rs` since 2026-10-15.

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
  arXiv:2408.11450 (Canova, Kališnik, Moser, Rieck & Žegarac, above). Used
  only as an external oracle: *run* out of tree by
  `rust/tda-core/tests/fixtures/ellipsoid/gen_ellipsoid_fixture.py` to record oracle fixture numbers
  for the Rips-type ellipsoid complex; its source was read to match its
  fitting conventions. No code from it is in this repository or
  redistributed (a test-only helper that followed its
  `find_intersection_radius` was deleted on 2026-10-10).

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

### Dionysus 2 (PyPI `dionysus` 2.2.3) — modified BSD

- **License:** modified (3-clause) BSD (`THIRD_PARTY_LICENSES.md`, where it
  is listed as evaluated for vendoring and not vendored).
- **Version:** 2.2.3
- **Source:** https://github.com/mrzv/dionysus
- **Used for:** the zigzag oracle since 2026-10-04.
  `scripts/generate_zigzag_oracles.py` runs its
  `zigzag_homology_persistence` out of tree on 24 sequences with removals and
  reinsertions and commits the barcodes as `test/fixtures/python_zigzag.json`,
  which `test/python_zigzag.test.mjs` checks; `scripts/check_python_oracles.py`
  regenerates them into a temporary directory for the live check. Its
  `zigzag-cone.h` was also read as prior art for `archive/cpp:test/native/zigzag_fast.hpp`
  (part b; its Rust port `rust/tda-core/src/zigzag.rs` was written from that
  C++ alone); no code is copied from it.

### geoo89/rhomboidtiling — MIT (CGAL-bound at link time)

- **License:** MIT, but requires CGAL to build (hence GPL/LGPL at link
  time); not built as part of this package.
- **Source:** https://github.com/geoo89/rhomboidtiling
- **Used for:** the reference implementation of the rhomboid bifiltration
  of Corbet, Kerber, Lesnick, & Osang, used by
  `rust/tda-core/tests/fixtures/kfold/gen_kfold_fixture.py` as an out-of-tree
  oracle generator to produce `rust/tda-core/tests/fixtures/kfold/rhomboidtiling.txt`
  (until 2026-10-16 `archive/cpp:test/native/kfold_fixture.txt`) for the k-fold cover complex.
  The k-fold cover builder (`archive/cpp:test/native/kfold_cover.hpp`, since 2026-10-15
  `rust/tda-core/src/kfold`) was written from the Edelsbrunner–Osang papers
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
  3.12.0, distinct from the GUDHI 3.11.0 C++ headers this package compiled
  against until 2026-10-05 (and that three native tests used as an oracle
  until 2026-10-16; their GUDHI results are recorded fixtures since:
  `rust/tda-core/tests/persistence_gudhi.rs`, `alpha_native_gudhi.rs`). `test/fixtures/delaunay_cech/gudhi_oracle.json` records
  `DelaunayCechComplex` diagrams (precision `exact` and `fast`;
  `scripts/generate_delaunay_cech_oracle.py`), the external check of the
  Delaunay–Čech complex; that Python module is GPL v3 (CGAL), used out of
  tree only (`THIRD_PARTY_LICENSES.md`). The Rust geometry results are
  validated against the former CGAL-backed binary, not against Python GUDHI
  (`WASM_HONESTY.md`). The behaviour of the GUDHI-backed engine before
  2026-10-05 is kept as recorded oracles (`test/fixtures/no_gudhi/`,
  `test/fixtures/flat_api/`, `test/fixtures/engine_routing/`).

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
  virtualenv and called from
  `rust/tda-core/tests/fixtures/ellipsoid/gen_ellipsoid_fixture.py` as an
  independent numerical oracle for the ellipsoidal Čech complex (agrees to
  1.4e-13 relative over 2232 edges). Not a build, test, or runtime
  dependency of the shipped package.

---

## Not covered here

Software the repository explicitly evaluated and **rejected** for vendoring,
and that was never used to generate any fixture data —
`shill1729/ellph` (no license; not built, not consulted for numbers)
and FZZ/FastZigzag's own reference code (no license; "please do not
redistribute"; not read) — is documented in
[`THIRD_PARTY_LICENSES.md`](../THIRD_PARTY_LICENSES.md) but is intentionally
omitted from this page, since it was neither compiled/vendored (part a), nor
the source of an implemented algorithm (part b), nor used to produce any
oracle data (part c).
