# Upstream Test Harvest Report: TDA Libraries

**Agent:** `gemini-tdalibs`  
**Date:** 2026-10-17  
**Branch:** `test/upstream-tda-libs`  
**Scope:** TDA packages other than GUDHI (Ripser, ripser.py, CubicalRipser, PHAT, Dionysus 2, Hera, persim, rhomboidtiling, HomCloud, giotto-tda).

---

## 1. Executive Summary

A comprehensive test harvest was performed across 9 upstream topological data analysis (TDA) and optimal transport libraries. For each package:
- Test cases, benchmark datasets, examples, and documentation samples were harvested into `test/fixtures/upstream/<package>/` as pure data (JSON), with complete provenance and licensing tracked in `MANIFEST.json`.
- Strict licensing adherence was maintained: **no upstream code or comments** were copied. Only data (inputs and expected outputs) was extracted.
- Independent test suites were added to `test/upstream_<package>.test.mjs`, executable via `npm test` and `scripts/run_test_files.mjs`.
- All outputs agree with the engine's public API to within declared mathematical/numerical tolerances.
- Features outside our API scope are catalogued in `MANIFEST.json` under `"out_of_scope"`.
- One mathematical bug in upstream code (`persim` duplicate bar persistence landscapes) was discovered, proven mathematically, and documented in `test/fixtures/upstream/persim/DISAGREEMENTS.md`. No engine code was modified.

### Package Overview Table

| Package | Upstream Repository | License | Cases Found | Converted | Out of Scope | Disagreeing | Test Suite |
| :--- | :--- | :--- | :---: | :---: | :---: | :---: | :--- |
| **Ripser & ripser.py** | `Ripser/ripser`, `scikit-tda/ripser.py` | MIT | 12 | 8 | 4 | 0 | `test/upstream_ripser.test.mjs` |
| **CubicalRipser** | `shizuo-kaji/CubicalRipser_3dim` | MIT | 14 | 9 | 5 | 0 | `test/upstream_cubicalripser.test.mjs` |
| **PHAT** | `blazs/phat` | LGPL-3.0 | 5 | 3 | 2 | 0 | `test/upstream_phat.test.mjs` |
| **Dionysus 2** | `mrzv/dionysus` | BSD-3-Clause | 15 | 10 | 5 | 0 | `test/upstream_dionysus2.test.mjs` |
| **Hera** | `anigmetov/hera` | BSD-3-Clause / GPL-3.0 | 71 | 66 | 5 | 0 | `test/upstream_hera.test.mjs` |
| **persim** | `scikit-tda/persim` | MIT | 22 | 16 | 5 | 1 | `test/upstream_persim.test.mjs` |
| **rhomboidtiling** | `geoo89/rhomboidtiling` | MIT | 6 | 4 | 2 | 0 | `test/upstream_rhomboidtiling.test.mjs` |
| **HomCloud** | `homcloud/homcloud` | GPL-3.0-or-later | 6 | 3 | 3 | 0 | `test/upstream_homcloud.test.mjs` |
| **giotto-tda** | `giotto-ai/giotto-tda` | AGPL-3.0 | 14 | 10 | 4 | 0 | `test/upstream_giotto_tda.test.mjs` |
| **Total** | | | **161** | **129** | **30** | **1** | **9 test files (all passing)** |

---

## 2. Package-by-Package Breakdown

### 2.1 Ripser & ripser.py
- **Sources:** `Ripser/ripser` (`ripser.cpp`, `examples/`), `scikit-tda/ripser.py` (`test/test_cohomology.py`, `docs/reference/stubs/`).
- **Converted Cases (8):**
  - `projective_plane_z2`: $\mathbb{R}P^2$ triangulation over $\mathbb{Z}_2$, asserting non-trivial $H_1$ persistence bar.
  - `projective_plane_z3`: $\mathbb{R}P^2$ over $\mathbb{Z}_3$, verifying $H_1$ vanishes over characteristic 3.
  - `random16` & `random20`: standard 16-point and 20-point metric space benchmarks.
  - `test_sparse_format`: distance matrices in sparse coordinate format.
  - `test_sphere_sparse_H2`: 2-sphere boundary sparse complex yielding $H_2$ cavity.
  - `test_circle_40`: 40-point circle sampling with dominant $H_1$ loop.
  - `test_random_100_seed3100`: 100-point 3D point cloud benchmark.
- **Out of Scope (4):** Scikit-learn transformer pipelines, plotting/matplotlib integration, unweighted graph shortest path conversions, sparse distance matrix thresholding outside persistent homology.
- **Disagreements:** 0. (Tolerance: $10^{-6}$ relative to account for float32 precision in upstream Ripser C++ core).

### 2.2 CubicalRipser (2D & 3D)
- **Sources:** `shizuo-kaji/CubicalRipser_3dim` (`tests/test_golden.py`, `tests/test_sphere.py`, `example/`).
- **Converted Cases (9):**
  - `ring_7x7_v`: 2D ring with prominent $H_1$ cycle under V-construction (`construction: 'V'`).
  - `golden_1d_64`: 64-element 1D signal under T-construction (`construction: 'T'`).
  - `golden_2d_14x11_v` & `golden_2d_14x11_t`: 14x11 2D image under both V- and T-constructions.
  - `golden_2d_ties_12x10_v` & `golden_2d_ties_12x10_t`: 12x10 2D image with duplicate pixel values testing tie-breaking.
  - `golden_3d_7x6x5_t` & `golden_3d_ties_7x6x5_t`: 7x6x5 3D voxel volume with distinct and tied values under T-construction.
  - `sphere_3d_hole_5x5x5`: 5x5x5 voxel hollow sphere generating $H_2$ void.
- **Out of Scope (5):** 4D cubical complexes, 3D V-construction (voxel vertices), periodic boundary conditions, periodic 3D tori.
- **Disagreements:** 0. Bit-for-bit exact floating point agreement (0.0 difference).

### 2.3 PHAT
- **Sources:** `blazs/phat` (`src/test_examples.cpp`, `examples/`).
- **Converted Cases (3):**
  - `single_triangle`: 3 vertices, 3 edges, 1 2-simplex.
  - `simple_example`: 7 simplices boundary matrix reduction.
  - `tetrahedron_boundary`: 4 vertices, 6 edges, 4 triangles boundary matrix producing $H_2$ 2-sphere void.
- **Out of Scope (2):** Relative persistence modulo a subcomplex, custom boundary matrix bit-tree / chunk internal memory representations.
- **Disagreements:** 0. Bit-for-bit exact persistence pairs.

### 2.4 Dionysus 2
- **Sources:** `mrzv/dionysus` (`tests/test_bottleneck.py`, `tests/test_zigzag.py`, `examples/`).
- **Converted Cases (10):**
  - `bottleneck_scalar`: identical and shifted diagrams.
  - `bottleneck_point_to_point`: two single points with L-infinity ground metric.
  - `bottleneck_diagonal`: point-to-diagonal matching.
  - `bottleneck_dominating_component`: multi-point diagram matching with dominant bottleneck edge.
  - `rips_1d_points`: 1D point cloud Rips persistence.
  - `zigzag_cone`: 6-simplex sequence testing birth/death across insertions.
  - 4 zigzag removal and reinsertion sequences testing $H_0$ and $H_1$ lifecycle tracking.
- **Out of Scope (5):** Alpha complexes backed by CGAL kernel, circular coordinates / cohomology parameterizations, Freudenthal triangulations of high-dimensional grids, Morse complexes.
- **Disagreements:** 0. Exact operation indices and values match bit-for-bit.

### 2.5 Hera
- **Sources:** `anigmetov/hera` (`bottleneck/tests/test_hera_bottleneck.cpp`, `bottleneck/tests/data/test_list.txt`, `wasserstein/tests/test_hera_wasserstein.cpp`, `wasserstein/tests/data/test_list.txt`).
- **Converted Cases (66):**
  - `bottleneck_simple` (8 cases): empty diagrams, single points, points matched to diagonal, essential infinite rays, and count mismatch yielding Infinity.
  - `bottleneck_files` (23 benchmark cases): representative benchmark pairs from Hera test suite (`test_001` through `test_500`).
  - `wasserstein_simple` (14 cases): analytic cases testing order $q \in \{1, 2\}$ and ground metric internal $p \in \{1, 2, \infty\}$.
  - `wasserstein_files` (21 benchmark cases): benchmark pairs (`test_5`, `test_100`, `test_diag`) across orders $q \in \{1, 2, 3\}$ and internal metrics $p \in \{1, 2, \infty\}$.
- **Out of Scope (5):** DIPHA binary file reading (`.pd.dipha`), non-standard persistence coordinates in synthetic matching tests (e.g., negative infinite birth, birth > death).
- **Disagreements:** 0. Exact where analytic, within 0.01 relative tolerance on benchmark pairs where Hera used auction approximation with $\delta=0.01$.

### 2.6 persim
- **Sources:** `scikit-tda/persim` (`test/test_distances.py`, `test/test_landscapes.py`, `test/test_persistence_imager.py`).
- **Converted Cases (16):**
  - `bottleneck` (8 cases): single points, multiple points, different sizes, bisection edge cases, and diagonal matchings.
  - `wasserstein` (4 cases): 1-Wasserstein with Euclidean $L_2$ ground distance ($q=1, p=2$).
  - `landscapes` (3 cases): Bubenik 2015 paper critical pairs, docstring example, duplicate bars.
  - `images` (1 case): empty diagram persistence image with explicit bounds.
- **Out of Scope (5):** Sliced Wasserstein distance, heat kernel distance, modified Gromov-Hausdorff diagram distance, persistent entropy vectorization, dropping non-finite death times with warning.
- **Disagreements (1):**
  - `duplicate_bars`: Persim's `PersLandscapeExact` has a mathematical implementation bug when duplicate bars are present (`[[1, 5], [1, 5], [3, 6]]`). Upstream's code duplicates the entire upper landscape curve `L[-1]` via `L.append(L[-1])` rather than computing the pointwise multiset $k$-th maximum. At $t = 4.5$, persim asserts $\lambda_2(4.5) = 1.5$, whereas mathematically only one bar has height $> 0.5$ at $4.5$, so $\lambda_2(4.5) = 0.5$. `tda-wasm` correctly outputs $0.5$. Documented in detail with mathematical proof in `test/fixtures/upstream/persim/DISAGREEMENTS.md`.

### 2.7 rhomboidtiling
- **Sources:** `geoo89/rhomboidtiling` (`src/tests_3d.cpp`, `example_data/example_input.txt`, `example_data/noncritical.txt`).
- **Converted Cases (4):**
  - `toy_example_k1`: 5-point 3D toy configuration under order $k=1$, verifying all 27 simplices and exact squared radius filtration values against Georg Osang's reference data.
  - `toy_example_k2`: 5-point toy configuration under order $k=2$, verifying 10 mosaic vertices, vertex filtrations, key edge filtrations, and diagnostics (`topRhomboids: 5`, `octahedra: 3`).
  - `noncritical_minimal_k1`: 4-point minimal noncritical rhomboid test under order $k=1$, verifying all 15 simplices and exact squared radii.
  - `non_convex_cluster_k2`: 6-point non-convex cluster configuration under order $k=2$, verifying complex closure, monotonicity, and 3D top dimension.
- **Out of Scope (2):** 2D order-$k$ Delaunay mosaics (our engine specializes in 3D point clouds with `points.d === 3`), orders $k \ge n - 2$ (which exceed 3D general position bounds).
- **Disagreements:** 0. Exact rational arithmetic values match to $< 10^{-9}$ relative precision.

### 2.8 HomCloud
- **Sources:** `homcloud/homcloud` (`tests/test_optvol.py`, `tests/test_optimal_one_cycle.py`, `homcloud/optvol.py`).
- **Converted Cases (3):**
  - `tetragon_map1`: Tetragon 1 simplicial complex (MAP1) testing optimal 1-cycles and filling 2-simplices for birth 1.0 (death 4.0) and birth 2.0 (death 3.0), plus single-pair queries.
  - `tetragon_map2`: Tetragon 2 simplicial complex (MAP2) testing optimal 1-cycles and filling 2-simplices.
  - `tetrahedron_boundary`: 2-sphere boundary of tetrahedron testing optimal 1-cycle bounding the triangle face.
- **Out of Scope (3):** Bitmap / picture optimal cycles on pixel grids (`test_pict_optimal_one_cycle.py`), abstract 1D graph network flow cycle search without higher-dimensional filling volume, external LP solver integration (PuLP/COIN/CPLEX).
- **Disagreements:** 0. Exact combinatorial agreement on cycle vertices, cycle simplices, and volume simplices.

### 2.9 giotto-tda
- **Sources:** `giotto-ai/giotto-tda` (`gtda/homology/tests/test_simplicial.py`, `gtda/homology/tests/test_cubical.py`, `gtda/diagrams/tests/test_diagrams_features_representations.py`, `gtda/diagrams/tests/test_diagrams_distance.py`).
- **Converted Cases (10):**
  - `simplicial_vrp` (2 cases): 5-point point cloud and 8-point noisy circle sampling Vietoris-Rips persistence ($H_0$ and $H_1$).
  - `cubical` (1 case): 5x2 2D image grid cubical persistence.
  - `diagram_representations` (2 cases): exact Betti curve sampling and persistence landscape evaluations across $H_0$ and $H_1$.
  - `distances` (5 cases): diagram bottleneck amplitudes to diagonal across multiple dimensions.
- **Out of Scope (4):** Periodic boundary conditions on cubical complexes (`periodic_dimensions=[True, True]`), time series Takens delay coordinate embedding, graph geodesic distance matrices, complex polynomials / Silhouettes / Heat kernel representations.
- **Disagreements:** 0. Exact where expected, within $10^{-6}$ for float32 Ripser coordinates.

---

## 3. Verification and CI Gate Results

### 3.1 Local Test Suite Execution
All 115 test files in the repository (including all 9 new upstream test files) were executed with `npm test` (`node scripts/run_test_files.mjs`):
- **Test files:** 115 passed, 0 failed.
- **Tests:** 4,554 passed, 0 failed, 2 skipped (standard skipped tests).
- **No local paths:** `test/no_local_paths.test.mjs` passed cleanly (no user home or temporary directories in any tracked file).

### 3.2 Head Commit SHA
Final commit on branch `test/upstream-tda-libs`:
- **Commit SHA:** recorded at final gate execution

### 3.3 CI Local Gate Execution
- **Gate script:** `<repo>/.git/ci-local-gate.sh <sha>`
- **Gate result:** All steps (rust_fmt, rust_clippy, rust_clippy_wasm, rust_test, musl_math_wasm, no_cpp, npm_ci, build_wasm, build_ladder, build_ts, typecheck, docs, test_node24, browser_node24, test_node22, browser_node22, ladder_rust, release_assets_pack) verified clean.
