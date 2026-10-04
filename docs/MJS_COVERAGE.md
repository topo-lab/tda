# Where `src/geom/` is tested

A map, not a completeness certificate. Dedicated `.mjs` files exercise the
built `.wasm` through `GudhiPersistentCohomology`. Native ASan/UBSan
harnesses under `test/native/` exercise the C++ headers directly. Headers
with no public WASM export are not claimed as WASM-covered.

Policy claims live in [`WASM_HONESTY.md`](../WASM_HONESTY.md) and
[`REFERENCES.md`](./REFERENCES.md). This page only says which test file
touches which header.

| C++ file (`src/geom/`) | WASM `.mjs` | Native / notes |
|---|---|---|
| `alpha_complex.hpp` | `alpha_cutoff.test.mjs` | `test_alpha.cpp`. `regular_triangulation.hpp` is the Geogram path underneath. |
| `bottleneck.hpp` | `distance.test.mjs` | `test_bottleneck.cpp` |
| `box_filtration.hpp` | `box.test.mjs`, `degeneracy_regression.test.mjs` | `test_box.cpp` holds the independent oracles (arrangement vertices, all-subset nerve, Lemma 2.24). There is no Python box oracle. |
| `cech_complex.hpp` | `cech.test.mjs` | `test_cech.cpp` |
| `ellipsoid_cech.hpp` | `ellipsoid_cech.test.mjs` | `test_ellipsoid_cech.cpp`; fixture generator `gen_ellipsoid_fixture.py` |
| `ellipsoid_complex.hpp` | `ellipsoid.test.mjs` | `test_ellipsoid.cpp`; same fixture generator |
| `kdtree.hpp` | none | `test_kdtree.cpp` only. Written for ellipsoid kNN / pair search; not wired into the builders yet (TODO in `ellipsoid_complex.hpp`). No WASM export. |
| `kfold_cover.hpp` | `kfold.test.mjs` | `test_kfold.cpp` |
| `regular_triangulation.hpp` | none dedicated | Used by the alpha / k-fold WASM paths. Direct tests: `test_delaunay.cpp`, plus cases in `test_kfold.cpp` and `test_edge_cases.cpp`. |
| `sampling.hpp` | none dedicated | No WASM export. Native: `test_sampling.cpp`. WASM-visible only as farthest-point landmark selection inside `witness.test.mjs` and `sampling_regression.test.mjs` (both through `computeEuclideanWitnessComplex`). |
| `spheres.hpp` | none dedicated | Welzl ball used by alpha / k-fold. Native: `test_spheres.cpp`. |
| `spheres_nd.hpp` | `cech.test.mjs` (via `computeCechComplex`) | N-dimensional MEB. Native: `test_spheres.cpp`, `test_cech.cpp`. |
| `vertex_cubical_persistence.hpp` | `cubical_vertex.test.mjs`, `cubical_axes.test.mjs` | `test_vertex_cubical.cpp`, `test_cubical_axes.cpp` |
| `volume_optimal_cycle.hpp` | `volume_optimal.test.mjs`, `volume_optimal_regression.test.mjs` | `test_volume_optimal.cpp`. Experimental; scope in `VOLUME_OPTIMAL_CYCLE.md`. |
| `wing_complex.hpp` | `wing.test.mjs`, `wing_geometric_regression.test.mjs` | `test_wing.cpp`. First public implementation; no external reference code. |
| `witness_complex.hpp` | `witness.test.mjs` | `test_witness.cpp`. Weak witness only. |
| `zigzag_fast.hpp` | `zigzag.test.mjs`, `zigzag_differential.test.mjs`, `zigzag_ground_truth.test.mjs` | `test_zigzag_fast.cpp` |

`.mjs` tests initialize `GudhiPersistentCohomology` and `dispose()` the
instance they own (or share one for the life of `box.test.mjs`). Do not
leave a disposed object in a shared slot that later tests reuse.
