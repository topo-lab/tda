# Honesty: what this package is vs. what it is not

This document is the source of truth for claims in README, package.json, types, tests, and CI.
A previous pass confirmed these facts but failed to write them. This file records them.

## Changed in this tree vs. waiting on founder publish

### Changed here (docs / tests / goldens)

- Docs no longer treat `npm install tda-wasm` as a working install path.
- The only GitHub release is **v0.1.0**, asset **`tda-wasm-dist.tar.gz`** (not `tda-wasm-release.tar.gz`). There is **no v0.1.1**.
- Default Wasserstein methods use the selectively vendored Hera
  optimal-transport implementation. The former one-sided greedy approximation
  remains only under explicitly named `*Greedy` methods.
- The default Rips path is GUDHI 3.11.0 `Rips_complex`; the prior
  Boost/Emscripten compile-blocker claim did not reproduce with em++ 4.0.15.
  The old manual simplex-tree expansion remains available only through
  explicitly named `*Manual` fallback methods.
- Alpha golden is weighted 3D (dim 3, 29 simplices), not 4D unweighted 31 simplices.
- CI GUDHI 3.11.0 headers vs Python gudhi 3.12.0 ground_truth.json. Not claimed to match.
- Node 20 only in CI.

### Still waiting on founder publish (do not claim these exist)

- Public package registry: unpublished. Do not advertise `npm install tda-wasm` as working.
- Public repo: the GitHub repository is private.
- Real v0.1.1: there is no v0.1.1 GitHub release. Do not invent one.
- Issue #6 and other founder-owned follow-ups remain founder-side until they land.

## Implementation facts (do not inflate)

| Area | Fact |
| --- | --- |
| Wasserstein | Default methods call Hera's auction-based optimal-transport implementation (default relative-error tolerance 0.01; internal ground metric L-infinity). Explicit `*Greedy` methods retain the former one-sided approximation and must not be described as OT. The legacy fixture remains q=1 -> 0.3 and q=2 -> sqrt(0.03) under both algorithms because that matching was already optimal. A differential fixture proves the backend distinction: Hera 4 vs greedy 6 for q=1, and Hera sqrt(10) vs greedy sqrt(26) for q=2. |
| Bottleneck | Golden 0.1 on the same pair used in tests. |
| Rips | Default point-cloud and distance-matrix methods instantiate GUDHI 3.11.0 `Gudhi::rips_complex::Rips_complex<double>`. Explicit `*Manual` methods retain the former simplex-tree expansion as a differential-tested fallback. Experimental status is unchanged. |
| Alpha | Weighted 3D Alpha complex: dim 3, 29 simplices after the golden fix. |
| Geometry provenance | Alpha, Čech, bottleneck, subsampling and witness are original code in `src/geom/` plus the vendored Geogram Delaunay PSM, not GUDHI calls. They reproduce the former CGAL-backed binary's output on the recorded fixtures; that binary, not Python gudhi, is the oracle. The 2D wing complex is also original code in `src/geom/wing_complex.hpp`, derived from Weng–Zhao 2026 (no reference implementation exists); its oracle is the independent native harness in `test/native/test_wing.cpp`, not the former CGAL build. |
| Licensing | No CGAL header is included or compiled. Verify with `grep -ri cgal src/` (comments only) and by checking the built `.wasm` for CGAL symbols. |
| Witness | Euclidean *weak* witness complex only. No strong/exact witness complex. Implemented in `src/geom/witness_complex.hpp`, a transcription of GUDHI 3.11.0's `Witness_complex` enumeration (not a call into GUDHI's witness headers, which reach CGAL through `Euclidean_witness_complex`). Landmarks via deterministic farthest-point sampling, fixed starting index 0, not random. Pinned to `test/native/witness_fixture.hpp` — 20 cases, 457 simplices recorded from the former CGAL-backed binary — and differential-tested against that binary over 495 configurations. Python gudhi was still not run for this. |
| Wing | 2D **flag complex (Rips-type)** of pairwise (q,θ)-wing intersection (Weng–Zhao, AIMS Mathematics 11(1):785–809, 2026, doi:10.3934/math.2026034). **Never a nerve.** First public implementation; 3D is open research and is not attempted. Pair births are analytic (homothety 2×2 solves), not iterative re-intersection. Two normal modes: caller-supplied, or osculating-circle fit on kNN with PCA fallback. Estimated-normal failure modes (inflection, flips, two-scale coupling) are documented in the header. |
| Zigzag JSON | Insert-only SimplexTree subset, not a full zigzag filtration engine. |
| CI | GUDHI 3.11.0 headers, Node 20 only. |
| Ground truth | test/ground_truth.json recorded with Python gudhi 3.12.0. Do not claim CI headers match that Python package. |
| Precision | Triangulation combinatorics are exact — Geogram's own robust predicates decide them. Filtration VALUES are double precision, and degeneracy is judged by relative tolerance, not by an exact kernel. Values carry last-bit rounding. This is the same class of caveat the old `CGAL::Epick_d` build had; it is not a regression from it, and it is not exactness. |
| Emission order | The order of simplices among equal filtration values is not part of the API and is not guaranteed stable across versions or builds. Results are sets of (vertices, filtration) records. Do not pin tests or downstream code to array positions. |
| Reproducibility | For input in general position, repeated calls give identical output — same set, same order, same values (measured: 40/40 random double-precision clouds, 20-220 points). For exactly cospherical input (integer lattices in particular) the simplex SET itself is not reproducible: several regular triangulations are valid and Geogram picks among them with a randomized insertion order seeded from `std::random_device` plus a process-global RNG that advances between calls (measured: 40/40 integer-grid clouds differed between two calls in the same process). Different valid triangulations of the same cospherical points give homotopy-equivalent alpha complexes, so the persistence diagram is not expected to move — but that is reasoning, not a measurement here. This behavior predates the v0.2.0 CGAL removal work and is unchanged by it. |

## What not to claim

- Not all of GUDHI.
- Not published to the public package registry.
- Not a public GitHub repo until the founder makes it so.
- Not v0.1.1.
- Not that the explicitly named Wasserstein `*Greedy` methods are optimal
  transport; only the default methods use Hera.
- Not that CI GUDHI 3.11.0 equals the Python 3.12.0 ground-truth generator.
- Not strong/exact witness complex: only the Euclidean *weak* witness complex is implemented.
- Not random landmark sampling: witness complex landmarks use deterministic farthest-point sampling.
- Not that the wing complex is a nerve: it is the flag complex (Rips-type) of pairwise wing intersection. 2D only.
- Not that estimated wing normals match the paper's exact-sampling second-derivative normals: the paper never specifies an estimator; inflection, flips and two-scale coupling are documented failure modes.
- Not that `src/geom/` results are validated against Python gudhi: the oracle is
  the previous CGAL-backed WASM build, recorded as fixtures in `test/native/`.
  The wing complex is an exception: there is no former-CGAL oracle; native tests
  pin a closed form, an independent polygon-pair bisection, and theorem sign cases.
- Not that double-precision geometry is exact: near-degenerate input carries the
  same numerical caveats the old `CGAL::Epick_d` build had. Only the
  triangulation combinatorics are exact; filtration values are not.
- Not that simplex emission order is stable: it is not guaranteed across
  versions or builds, and consumers must not depend on it.
- Not that output is bit-reproducible on exactly degenerate (cospherical)
  input: it is not, and the simplex set itself can change between two calls.
  Reproducibility is claimed only for input in general position.

When in doubt, this file wins over marketing copy in README.
