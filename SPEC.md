# tda-wasm — SDD Specification

Spec-driven development contract. Changes land only if they satisfy a requirement here (or amend this spec first).

- **Status:** v0.2.0 unpublished; private repo; OSS launch gated on founder go-public
- **License:** MIT. CGAL is removed; every statically linked dependency is
  permissive (GUDHI MIT, Geogram BSD-3, Hera's BSD-3 components, Boost BSL-1.0,
  Eigen MPL-2.0). The build MUST NOT reintroduce a copyleft dependency.
- **Spec date:** 2026-08-27 (CGAL removal and MIT relicense)

## 1. Purpose

Unofficial WebAssembly build of selected GUDHI TDA algorithms, plus original permissive geometry in `src/geom/` and a few manual C++ paths. This is not a complete GUDHI port.

<<<<<<< HEAD
GUDHI-native (stable): cubical, persistent cohomology, zigzag (insert and remove), simplex tree. Permissive reimplementations in `src/geom/` (stable, pinned to the former CGAL build by native fixtures): weighted alpha, Cech, exact bottleneck, Euclidean weak witness. Experimental: GUDHI-native Rips (`Rips_complex`, with an explicitly named manual simplex-tree fallback), Rips-type ellipsoid complex (`src/geom/ellipsoid_complex.hpp`, 2D/3D, oracled against external implementations rather than a CGAL predecessor), Hera optimal-transport Wasserstein (with explicitly named greedy fallbacks), Betti curves, landscapes, and persistence images.
GUDHI-native (stable): cubical, persistent cohomology, zigzag (insert and remove), simplex tree. Permissive reimplementations in `src/geom/` (stable, pinned to the former CGAL build by native fixtures): weighted alpha, Cech, exact bottleneck, Euclidean weak witness. Experimental: GUDHI-native Rips (`Rips_complex`, with an explicitly named manual simplex-tree fallback), Hera optimal-transport Wasserstein (with explicitly named greedy fallbacks), Betti curves, landscapes, persistence images, and the 2D curvature-adaptive wing complex (first public implementation of Weng–Zhao 2026; flag / Rips-type, never a nerve; 2D only; pinned to independent native oracles, not the former CGAL build).
=======
GUDHI-native (stable): cubical, persistent cohomology, zigzag (insert and remove), simplex tree. Permissive reimplementations in `src/geom/` (stable, pinned to the former CGAL build by native fixtures): weighted alpha, Cech, exact bottleneck, Euclidean weak witness, k-fold cover (order-k Delaunay mosaic; pinned to the geoo89/rhomboidtiling oracle instead, which is a fixture GENERATOR only and is never vendored or linked). Experimental: GUDHI-native Rips (`Rips_complex`, with an explicitly named manual simplex-tree fallback), Hera optimal-transport Wasserstein (with explicitly named greedy fallbacks), Betti curves, landscapes, and persistence images.
>>>>>>> feat/kfold-cover

Client-side in browser, worker, or Node. GUDHI/Inria credit + MIT.

## 2. Current state (as-is)

API: GudhiPersistentCohomology; package.json exports map exists.
<<<<<<< HEAD
Build: scripts/build_ph.sh, currently 850 KiB wasm (870,489 bytes, BUILD_MODE=release). No CGAL headers required.
Tests: 195 Node tests. Wasserstein has Hera-vs-greedy differential coverage. Zigzag JSON GT is insert-only SimplexTree. Alpha golden is weighted 3D (29 simplices). 107 native tests in test/native/ under ASan/UBSan, pinned to CGAL-generated oracle fixtures except the ellipsoid family (see FR-2).
Build: scripts/build_ph.sh, currently 827 KiB wasm (846,659 bytes, BUILD_MODE=release). No CGAL headers required.
Tests: 184 Node tests. Wasserstein has Hera-vs-greedy differential coverage. Zigzag JSON GT is insert-only SimplexTree. Alpha golden is weighted 3D (29 simplices). 78 native tests in test/native/ under ASan/UBSan, pinned to CGAL-generated oracle fixtures, plus 21 wing-complex tests (circle closed form, Theorems 1–2 sign cases with T2.1 asserted as a paper erratum, independent polygon-pair bisection, Fig. 13 H1 on n=10 with the 2ε barcode convention). The wing JS wrapper tests require a WASM rebuild that exports `computeWingComplex`.
=======
Build: scripts/build_ph.sh, currently 898 KiB wasm (BUILD_MODE=release). No CGAL headers required.
Tests: 185 Node tests. Wasserstein has Hera-vs-greedy differential coverage. Zigzag JSON GT is insert-only SimplexTree. Alpha golden is weighted 3D (29 simplices). 91 native tests in test/native/ under ASan/UBSan, pinned to CGAL-generated oracle fixtures.
>>>>>>> feat/kfold-cover
CI: Node 20 only. Headers GUDHI 3.11.0 vs Python GT 3.12.0; do not claim they match. Native geometry tests run before the WASM build.
Packaging: Release v0.1.0 asset tda-wasm-dist.tar.gz. Not on the public package registry.
Docs: README honesty pass 2026-08-17. Benchmarks re-measured 2026-08-28 on the CGAL-free build (benchmarks/RESULTS.md, RESULTS_COMPARISON.md).
Known gap: Rips marshalling (issue 6). Not a speed boast.
Numerics: triangulation combinatorics are exact (Geogram's own predicates); filtration VALUES in `src/geom/` are double precision, with degeneracy detected by relative tolerance rather than by an exact kernel — the same class of caveat the former CGAL Epick_d path carried. Exactly degenerate input (coplanar, collinear, coincident) is handled by explicit lower-rank code paths. Default Wasserstein uses Hera's auction-based OT implementation with its default 0.01 relative-error tolerance; `*Greedy` methods are approximate fallbacks.
Ordering: the emission order of simplices among equal filtration values is NOT part of the public contract and is not guaranteed stable across versions or builds. For input in general position the whole output (set, order and values) is reproducible call to call; for exactly cospherical input it is not, because Geogram's randomized point insertion may pick a different valid regular triangulation on each call — see WASM_HONESTY.md.

## 3. Functional requirements

FR-1 API stability: exported surface is the public contract; breaking changes need a minor bump pre-1.0 and CHANGELOG.
<<<<<<< HEAD
FR-2 Correctness: GUDHI-native paths have Python GUDHI ground truth where claimed. `src/geom/` paths are pinned to fixtures generated from the former CGAL build (test/native/*_fixture.hpp); a fixture disagreement means the port is wrong. Exception, deliberate and stated: iterative-solver families with no CGAL predecessor are gated on an independent verifier plus external-implementation agreement instead of bit-exact pinning. The ellipsoid complex is the first such family — its primary gate is a K-function sign-change check that pins no iterative internals, backed by agreement with t-uda/ellphi (MIT) to 1.4e-13 and with the paper's own reference to within that reference's 1e-3 tolerance. Neither external implementation is vendored; see THIRD_PARTY_LICENSES.md. Default Wasserstein uses Hera and is differential-tested against the explicitly named greedy fallback. Zigzag JSON GT is insert-only. Top-dimension homology is never silently dropped (persistence_dim_max guards issues 2 and 3).
FR-3 Memory safety: Emscripten vectors deleted in try/finally.
FR-4 Environments: browser, worker, Node >=18 ESM. CI currently tests Node 20 only.
FR-5 Handle-based complex API planned (issue 6).
FR-6 Honest complex labelling: a construction is called a nerve only if a nerve lemma applies to it. The ellipsoid complex is a *flag* complex built from pairwise intersections, which is what its source paper builds and says it builds; presenting it as a nerve or as an ellipsoidal Cech complex is a spec violation. A true ellipsoidal Cech (nerve) builder is a separate future construction and does not exist in this package.
=======
FR-2 Correctness: GUDHI-native paths have Python GUDHI ground truth where claimed. `src/geom/` paths are pinned to fixtures generated from the former CGAL build (test/native/*_fixture.hpp); a fixture disagreement means the port is wrong. The k-fold cover is pinned to test/native/kfold_fixture.txt, generated from the CGAL-backed geoo89/rhomboidtiling reference; it is additionally cross-checked at k=1 against the weighted alpha complex and at small n against an exhaustive brute force with exact in-sphere signs. Default Wasserstein uses Hera and is differential-tested against the explicitly named greedy fallback. Zigzag JSON GT is insert-only. Top-dimension homology is never silently dropped (persistence_dim_max guards issues 2 and 3).
FR-3 Memory safety: Emscripten vectors deleted in try/finally.
FR-4 Environments: browser, worker, Node >=18 ESM. CI currently tests Node 20 only.
FR-5 Handle-based complex API planned (issue 6).
FR-6 Guarantee labels: any construction that is not the exact object must carry an explicit guarantee tag in API docs and UI. The k-fold cover slice is labelled "exact (order-k Delaunay nerve)" because the Almost Nerve lemma (Edelsbrunner-Osang, SoCG 2018) makes its persistence equal to multicover persistence; sparse or surrogate multicover routes (Buchet-Dornelas-Kerber (1+eps), Alonso (1+eps)-interleaved, the Blaser-Brun-Gardaa-Salbu core filtration with its factor-3 interleaving) MUST NOT be shipped without one.
>>>>>>> feat/kfold-cover

## 4. Non-functional requirements

NFR-1 MIT. Every statically linked dependency must stay permissive; adding a GPL or LGPL dependency to the WASM build is a spec violation, not an implementation detail. Verify with `grep -ri cgal src/` and by checking THIRD_PARTY_LICENSES.md against what scripts/build_ph.sh actually compiles.
NFR-2 Release wasm: assertions off, SIMD + wasm-exceptions on.
NFR-3 Strict TypeScript stays enabled.
NFR-4 After go-public, the package must be consumable without building.
NFR-5 Do not publish private benchmark tables on the public web.

## 5. Verification

V-1 test + typecheck, plus test/native/run.sh for `src/geom/` changes. Publish scripts wait on founder go-public.
V-2 CI is Node 20 only. Do not claim an 18/20 matrix until it exists.
V-3 Pack audit before a real public release.
V-4 Provenance publish only after go-public.

## 6. Proposed updates (ranked)

1. Founder go-public: public GitHub and package launch. Until then README must not recommend a working registry install.
2. Handle-based complex API (issue 6). Target v0.3.0.
3. Optional later: benchmark the Hera-enabled Wasserstein path.
4. OSS scaffolding after the repo is public.

NFR-6 Emission order among equal filtration values is not a stability guarantee. Consumers must treat results as sets of (vertices, filtration) records. Reproducibility of the simplex SET is guaranteed only for input in general position.

## 7. Out of scope

- Exact-predicate builds beyond what Geogram already provides.
- The strong witness complex; only the weak variant is implemented.
- The full (r, k) multicover bifiltration and the half-integer (slab) slices: the engine is one-parameter and only the fixed-k slice is implemented.
- Weighted multicover slices: the level-by-level construction is proven for unweighted points only (arXiv:2011.03617, Theorem 5); weighted input throws.
- The k-fold cover outside 3D, or on input of lower affine rank.
- The explicitly named Wasserstein `*Greedy` fallbacks are not optimal transport.
- Claiming a complete GUDHI port.
- The ellipsoid complex above ambient dimension 3: 2D and 3D only, and higher dimensions throw rather than degrade.
- The ellipsoidal Cech (nerve) complex of arXiv:2606.01548. Only the Rips-type flag complex of arXiv:2408.11450 is implemented.
- 3D wing complexes (open research; this tree implements the paper's 2D scope only).
- Calling the wing complex a nerve: it is the flag complex of pairwise wing intersection.
