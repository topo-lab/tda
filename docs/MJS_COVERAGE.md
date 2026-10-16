# Where `src/geom/` is tested

Since 2026-10-16 no C++ is compiled into the module: the headers below are
in `test/native/` as the oracles of their Rust ports (the last two,
`regular_triangulation.hpp` and `rust_geometry.hpp`, moved there from
`src/geom/` on that day).

A map, not a completeness certificate. Dedicated `.mjs` files exercise the
built `.wasm` through the package's functions (`@topolab/tda-wasm`, after
`await load()`). Native ASan/UBSan
harnesses under `test/native/` exercise the C++ headers directly. Headers
with no public WASM export are not claimed as WASM-covered.

Policy claims live in [`WASM_HONESTY.md`](../WASM_HONESTY.md) and
[`REFERENCES.md`](./REFERENCES.md). This page only says which test file
touches which header. The bottleneck distance and the 2D V-construction were
in `src/geom/` until 2026-10-05 (`bottleneck.hpp`,
`vertex_cubical_persistence.hpp`); they moved to the Rust core (`rust/`,
tested by `cargo test`, `rust_core.test.mjs`, `engine_routing.test.mjs`,
`distance.test.mjs`, `cubical_vertex.test.mjs`, `cubical_axes.test.mjs`).
Since 0.3.0 the diagram distances are ot-wasm's ot-core code, copied verbatim
into `rust/ot-diagram` (its oracle tests in `rust/ot-diagram/tests`).
`simplex_tree_view.hpp` (the adapter that fed GUDHI's simplex tree to the
reducer) was removed with GUDHI on 2026-10-05; its adapter now lives in
`test/native/test_tree_persistence.cpp`, the one place a tree is still read.
The persistence reducer `twist_persistence.hpp` and the zigzag engine
`zigzag_fast.hpp` left `src/geom/` and the module on 2026-10-11 for their
Rust ports, `rust/tda-core/src/persistence` and `rust/tda-core/src/zigzag.rs`
(tested by `cargo test`, which reproduces the diagrams and refusals recorded
from the C++ in `rust/tda-core/tests/fixtures`). Every suite that calls
`persistence`, a builder's `…Persistence` function, `cubicalPersistence` of
grids of 1 or 4 to 16 axes or `zigzagPersistence` exercises the ports
(`alpha_oracle.test.mjs`, `engine_routing.test.mjs`, `no_gudhi.test.mjs`,
`exact_simplex_pairs.test.mjs`, `zigzag.test.mjs`,
`zigzag_differential.test.mjs`, `zigzag_ground_truth.test.mjs`,
`zigzag_validation.test.mjs`, `python_zigzag.test.mjs` among them). The two
C++ files stay in `test/native/` for one release as oracles:
`test_alpha_persistence.cpp` and `test_tree_persistence.cpp` test the
reducer (against GUDHI's own cohomology, a development-time oracle, and a
plain column reduction), `test_zigzag_fast.cpp` the zigzag engine (the input
contract's refusals too).

| C++ file (`src/geom/`) | WASM `.mjs` | Native / notes |
|---|---|---|
| `alpha_complex.hpp` (oracle in `test/native` since 2026-10-15; the module runs `rust/tda-core/src/alpha`) | `alpha_dcech_oracle.test.mjs` (bit for bit against the recording of the C++ build), `alpha_huge_weights.test.mjs` (weights up to 2^1022: the simplices of W = 2^64, values of the power-of-two-rescaled input), `alpha_rank_far.test.mjs` (points far from the origin against exact rationals), `alpha_cutoff.test.mjs`, `alpha_oracle.test.mjs` | `test_rust_alpha_dcech.cpp` (the Rust against this C++, bit for bit, and the diagrams against the C++ reducer); `rust/tda-core/tests/alpha_dcech_fixtures.rs` (3,350 outputs of this C++ recorded as a fixture); `test_alpha.cpp`, `test_alpha_fast.cpp`. `regular_triangulation.hpp` (the Rust triangulations) is underneath. |
| `box_filtration.hpp` (since 2026-10-15 in `test/native`; the module runs its Rust port, `rust/tda-core/src/boxes.rs`) | `box.test.mjs`, `box_oracle.test.mjs` (the C++ builder's outputs, recorded before the port), `degeneracy_regression.test.mjs` | `test_box.cpp` holds the independent oracles (arrangement vertices, all-subset nerve, Lemma 2.24); `benchmarks/rust_box` the native differential against the port. There is no Python box oracle. |
| `cech_complex.hpp` (oracle in `test/native` since 2026-10-15; the module runs `rust/tda-core/src/geometry/cech.rs` and `nerve.rs`) | `cech_witness.test.mjs` (bit for bit against the recording of the C++ build), `cech.test.mjs`, `delaunay_cech.test.mjs` (the full Čech diagram as the oracle) | `test_rust_geometry.cpp` (the Rust against this C++, bit for bit); `test_cech.cpp`; `test_delaunay_cech.cpp` (the value rule, against the frozen previous builder `cech_reference.hpp`) |
| `coupled_alpha_2d.hpp` (in `test/native` since 2026-10-15; the module runs the Rust port) | `coupled_alpha.test.mjs` (analytic values, the survivor sub-complex against the weighted alpha builder, the CL(4) ladder), `coupled_alpha_fixtures.test.mjs` (84 calls recorded from the C++ builder, bit for bit) | `test_coupled_alpha.cpp` holds the independent oracles (disk/halfspace arrangement feasibility for every subset, F2 image ranks against the Čech backend) |
| `delaunay_cech.hpp` (oracle in `test/native` since 2026-10-15; the module runs `rust/tda-core/src/alpha/delaunay_cech.rs`) | `alpha_dcech_oracle.test.mjs`, `delaunay_cech.test.mjs` (against the full Čech complex and GUDHI's `DelaunayCechComplex`) | `test_rust_alpha_dcech.cpp`; `test_delaunay_cech.cpp`; GUDHI fixture generator `scripts/generate_delaunay_cech_oracle.py` |
| `ellipsoid_cech.hpp` (since 2026-10-15 in `test/native`; the module runs its Rust port, `rust/tda-core/src/ellipsoid/cech.rs`) | `ellipsoid_cech.test.mjs`, `ellipsoid_cech_oracle.test.mjs` (the C++ builder's outputs, recorded before the port) | `test_ellipsoid_cech.cpp`; fixture generator `gen_ellipsoid_fixture.py`; `benchmarks/rust_ellipsoid_cech` the native differential against the port |
| `ellipsoid_complex.hpp` (since 2026-10-15 in `test/native`; the module runs its Rust port, `rust/tda-core/src/ellipsoid`) | `ellipsoid.test.mjs`, `ellipsoid_oracle.test.mjs` (the C++ builder's outputs, recorded before the port) | `test_ellipsoid.cpp`; same fixture generator; `benchmarks/rust_ellipsoid` the native differential against the port |
| `kdtree.hpp` (oracle in `test/native` since 2026-10-15; the module runs `rust/tda-core/src/geometry/kdtree.rs`) | `cech_witness.test.mjs`, `witness.test.mjs`, `witness_voc.test.mjs` (through the witness builder's nearest landmarks, dims 2-3, more than 64 landmarks) | `test_rust_geometry.cpp` (the Rust against this C++, bit for bit); `test_kdtree.cpp`; `test_witness_fast.cpp` checks the witness rows it serves against the full sorted table. Written for ellipsoid kNN / pair search, not wired into the ellipsoid builders yet (TODO in `ellipsoid_complex.hpp`). No WASM export of its own. |
| `kfold_cover.hpp` (since 2026-10-15 a test oracle in `test/native`; the module runs its Rust port, `rust/tda-core/src/kfold`) | `kfold.test.mjs`, `kfold_port_oracle.test.mjs` (168 cases recorded from the C++ builder before the Rust port) | `test_kfold.cpp`; `test_rust_kfold.cpp` (the Rust builder against this oracle, bit for bit); its exact signs (Rust, `rust/tda-core/src/triangulation/exact.rs`) against Geogram's recorded ones in `rust/tda-core/tests/triangulation_geogram.rs` |
| `regular_triangulation.hpp` (in `test/native` since 2026-10-16; until then in `src/geom/`, though no longer compiled into the module) | `global_module.test.mjs` (each alpha / k-fold / Delaunay–Čech / Čech entry point as an engine's first call, with a global `module`: issue #21, when they reached Geogram's initialization) | Used by the C++ oracles of the alpha / k-fold / Delaunay–Čech builders; every entry point calls the Rust triangulations (`rust/tda-core/src/triangulation`, their own `cargo test` suite). Direct tests: `test_delaunay.cpp`, `rust/tda-core/tests/triangulation_geogram.rs` (against the recorded outputs of the Geogram path it replaced), plus cases in `test_kfold.cpp`, `test_edge_cases.cpp` and `test_delaunay_cech.cpp` (merged repeated sites, the 2D Morton order); through WASM, `test/triangulation_oracle.test.mjs`. |
| `sampling.hpp` (oracle in `test/native` since 2026-10-15; the module runs `rust/tda-core/src/geometry/sampling.rs`) | `cech_witness.test.mjs` (through the witness complex) | `test_rust_geometry.cpp` (the Rust against this C++, bit for bit); No WASM export. Native: `test_sampling.cpp` (the greedy permutation checked against its definition, ties included), `test_witness_fast.cpp` (landmark for landmark against the frozen copy in `witness_reference.hpp` on clouds without exact ties). WASM-visible only as farthest-point landmark selection inside `witness.test.mjs`, `witness_voc.test.mjs` and `sampling_regression.test.mjs` (all through `witnessComplex`). |
| `spheres.hpp` (oracle in `test/native` since 2026-10-15; the module runs the power sphere of `rust/tda-core/src/geometry/power_sphere.rs`) | `cech_witness.test.mjs` (through alpha and k-fold) | `test_rust_geometry.cpp` (the Rust against this C++, bit for bit); Welzl ball used by alpha / k-fold. Native: `test_spheres.cpp`. |
| `spheres_nd.hpp` (oracle in `test/native` since 2026-10-15; the module runs `rust/tda-core/src/geometry/ball.rs`) | `cech_witness.test.mjs`, `cech.test.mjs` (via `cechComplex`) | `test_rust_geometry.cpp` (the Rust against this C++, bit for bit); N-dimensional MEB. Native: `test_spheres.cpp`, `test_cech.cpp`. |
| `volume_optimal_cycle.hpp` (since 2026-10-15 a test oracle in `test/native`; the module runs its Rust port, `rust/tda-core/src/voc`) | `volume_optimal.test.mjs`, `volume_optimal_regression.test.mjs`, `volume_optimal_exhaustive.test.mjs`, `witness_voc.test.mjs` (oracle recorded from the build before the 2026-10-05 rewrite), `volume_optimal_oracle.test.mjs` (oracle recorded from the C++ engine before the Rust port) | `test_volume_optimal.cpp`; `test_volume_optimal_fast.cpp` against the frozen pre-rewrite copy in `volume_optimal_reference.hpp`; `benchmarks/rust_voc/` (Rust against both). Experimental; scope in `VOLUME_OPTIMAL_CYCLE.md`. |
| `wing_complex.hpp` (since 2026-10-15 a test oracle in `test/native`; the module runs its Rust port, `rust/tda-core/src/wing`) | `wing.test.mjs`, `wing_geometric_regression.test.mjs`, `wing_oracle.test.mjs` (oracle recorded from the C++ builder before the Rust port) | `test_wing.cpp`; `benchmarks/rust_wing/` (Rust against the header). Written from the paper; no external reference code. |
| `witness_complex.hpp` (oracle in `test/native` since 2026-10-15; the module runs `rust/tda-core/src/geometry/witness.rs`) | `cech_witness.test.mjs`, `witness.test.mjs`, `witness_voc.test.mjs` (oracle recorded from the build before the 2026-10-05 rewrite, and a brute force of the definition, `fixtures/witness_voc/reference.mjs`), `no_gudhi.test.mjs`, `python_oracles.test.mjs` | `test_rust_geometry.cpp` (the Rust against this C++, bit for bit); `test_witness.cpp` (CGAL-binary fixture); `test_witness_fast.cpp` against the frozen pre-rewrite copy in `witness_reference.hpp`. Weak witness only. |

`.mjs` tests `await load()` before their first call; the loaded module is
shared by every test in the process, so a test that calls `unload()` loads it
again before the tests after it run.
