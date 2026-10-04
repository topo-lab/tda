# `.mjs` WASM integration coverage for `src/geom/`

This document confirms that every original algorithm in `src/geom/` has at
least one `.mjs` test that exercises the built `.wasm` (not just native C++).

| C++ file (`src/geom/`) | `.mjs` test(s) | Coverage notes |
|---|---|---|
| `alpha_complex.hpp` | `alpha_cutoff.test.mjs` | Weighted alpha + `maxSquaredRadius` cutoff |
| `bottleneck.hpp` | `distance.test.mjs` (bottleneck comparison) | Bottleneck distance via `GudhiPersistentCohomology` wrapper |
| `box_filtration.hpp` | `box.test.mjs` | Full structural + quantization + determinism tests |
| `cech_complex.hpp` | `cech.test.mjs` | Cech complex fixtures |
| `kdtree.hpp` | (used by witness / ellipsoid) | Indirect; covered via `witness.test.mjs` and `ellipsoid.test.mjs` |
| `kfold_cover.hpp` | `kfold.test.mjs` | K-fold cover fixtures |
| `ellipsoid_complex.hpp` | `ellipsoid.test.mjs` | Rips-type ellipsoid fixtures |
| `ellipsoid_cech.hpp` | `ellipsoid_cech.test.mjs` | True nerve ellipsoidal Čech fixtures |
| `sampling.hpp` | `sampling_regression.test.mjs` (new) | Deterministic farthest-point sampling |
| `sphere.hpp` / `spheres.hpp` | `cech.test.mjs` | Smallest enclosing ball (Welzl, reference incomplete) |
| `spheres_nd.hpp` | `cech.test.mjs` | N-dimensional sphere computations |
| `wing_complex.hpp` | `wing.test.mjs`, `wing_geometric_regression.test.mjs` (new) | First public implementation; geometric fixtures added |
| `witness_complex.hpp` | `witness.test.mjs` | Weak witness complex fixtures |
| `volume_optimal_cycle.hpp` | `volume_optimal.test.mjs`, `volume_optimal_regression.test.mjs` (new) | Experimental; regression fixtures for invalid inputs |
| `zigzag_fast.hpp` | `zigzag.test.mjs`, `zigzag_differential.test.mjs`, `zigzag_ground_truth.test.mjs` | FastZigzag conversion + GUDHI differential comparison |
| `vertex_cubical_persistence.hpp` | `cubical_vertex.test.mjs`, `cubical_axes.test.mjs` | Vertex cubical persistence |

All `.mjs` files use `GudhiPersistentCohomology` initialized with `await`
and `dispose()` at the end, matching the public wrapper contract
(`CLAUDE.md`, `README.md`).
