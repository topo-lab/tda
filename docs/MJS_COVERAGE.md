# Where the former C++ geometry is tested

Since 2026-10-16 the repository has no C or C++: the headers below, which
were the oracles of their Rust ports in test/native, are on the branch
`archive/cpp` (tag `archive/cpp-2026-10-16`; read one with
`git show archive/cpp:test/native/<file>`), with the native test suite that
ran them. Before they left main, every native test was replaced by a
fixture recorded from the C++ (or from GUDHI, or the CGAL-build data the
headers held) or by a port to Rust; the third column names those tests
(research report 22 has the test-by-test audit).

A map, not a completeness certificate. Dedicated `.mjs` files exercise the
built `.wasm` through the package's functions (`@topolab/tda-wasm`, after
`await load()`). The Rust tests (`cargo test --workspace`, under
`rust/tda-core/tests/` unless named otherwise) exercise the Rust ports
directly. Headers with no public WASM export are not claimed as
WASM-covered.

Policy claims live in [`WASM_HONESTY.md`](../WASM_HONESTY.md) and
[`REFERENCES.md`](./REFERENCES.md). This page only says which test file
touches which header. The bottleneck distance and the 2D V-construction were
in `src/geom/` until 2026-10-05 (`bottleneck.hpp`,
`vertex_cubical_persistence.hpp`); they moved to the Rust core (`rust/`,
tested by `cargo test`, `rust_core.test.mjs`, `engine_routing.test.mjs`,
`distance.test.mjs`, `cubical_vertex.test.mjs`, `cubical_axes.test.mjs`).
Since 0.3.0 the diagram distances are ot-wasm's ot-core code, copied verbatim
into `rust/ot-diagram` (its oracle tests in `rust/ot-diagram/tests`).
historical `simplex_tree_view.hpp` (the adapter that fed GUDHI's simplex tree to the
reducer) was removed with GUDHI on 2026-10-05; its adapter lived on in
the native `archive/cpp:test/native/test_tree_persistence.cpp` until 2026-10-16, whose GUDHI
comparisons are now the recorded fixture `rust/tda-core/tests/fixtures/persistence_gudhi/cases.txt`, checked by `persistence_gudhi.rs`.
The persistence reducer `archive/cpp:test/native/twist_persistence.hpp` and the zigzag engine
`archive/cpp:test/native/zigzag_fast.hpp` left `src/geom/` and the module on 2026-10-11 for their
Rust ports, `rust/tda-core/src/persistence` and `rust/tda-core/src/zigzag.rs`
(tested by `cargo test`, which reproduces the diagrams and refusals recorded
from the C++ in `rust/tda-core/tests/fixtures`). Every suite that calls
`persistence`, a builder's `…Persistence` function, `cubicalPersistence` of
grids of 1 or 4 to 16 axes or `zigzagPersistence` exercises the ports
(`alpha_oracle.test.mjs`, `engine_routing.test.mjs`, `no_gudhi.test.mjs`,
`exact_simplex_pairs.test.mjs`, `zigzag.test.mjs`,
`zigzag_differential.test.mjs`, `zigzag_ground_truth.test.mjs`,
`zigzag_validation.test.mjs`, `python_zigzag.test.mjs` among them). The two
C++ files were oracles in test/native until 2026-10-16 (now on the branch
`archive/cpp`); the native tests of the reducer against GUDHI's own
cohomology are recorded fixtures (`persistence_gudhi.rs`,
`alpha_native_gudhi.rs`), and those of the zigzag engine are covered by
`zigzag.rs` (the input contract's refusals too).

| C++ file (`src/geom/`; now `archive/cpp:test/native/`) | WASM `.mjs` | Rust tests on main (what replaced the native tests) / notes |
|---|---|---|
| `archive/cpp:test/native/alpha_complex.hpp` (an oracle from 2026-10-15 to 2026-10-16; the module runs `rust/tda-core/src/alpha`) | `alpha_dcech_oracle.test.mjs` (bit for bit against the recording of the C++ build), `alpha_huge_weights.test.mjs` (weights up to 2^1022: the simplices of W = 2^64, values of the power-of-two-rescaled input), `alpha_rank_far.test.mjs` (points far from the origin against exact rationals), `alpha_cutoff.test.mjs`, `alpha_oracle.test.mjs` | `alpha_dcech_fixtures.rs` (3,350 outputs of this C++ recorded as a fixture, with the diagrams of the C++ reducer); `alpha_native_cpp.rs` (the fast-path, refusal, extreme-scale and benchmark inputs of `archive/cpp:test/native/test_alpha_fast.cpp` and `bench.cpp`, recorded; the CGAL-build values of `archive/cpp:test/native/alpha_fixture.hpp`; the properties of `archive/cpp:test/native/test_alpha.cpp`); `alpha_native_gudhi.rs` (GUDHI's order and pairs, recorded); the radix order in `src/alpha/tests.rs`. The Rust triangulations are underneath. |
| `archive/cpp:test/native/box_filtration.hpp` (an oracle from 2026-10-15 to 2026-10-16; the module runs its Rust port, `rust/tda-core/src/boxes.rs`) | `box.test.mjs`, `box_oracle.test.mjs` (the C++ builder's outputs, recorded before the port), `degeneracy_regression.test.mjs` | `box_oracles_from_native.rs` and `src/boxes/native_oracles.rs` hold the independent oracles of `archive/cpp:test/native/test_box.cpp`, ported (arrangement vertices, all-subset nerve, Lemma 2.24); `box_engine_fixtures.rs` (633 outputs of the native differential, recorded). There is no Python box oracle. |
| `archive/cpp:test/native/cech_complex.hpp` (an oracle from 2026-10-15 to 2026-10-16; the module runs `rust/tda-core/src/geometry/cech.rs` and `nerve.rs`) | `cech_witness.test.mjs` (bit for bit against the recording of the C++ build), `cech.test.mjs`, `delaunay_cech.test.mjs` (the full Čech diagram as the oracle) | `geometry_witness_cpp.rs` (the differential `archive/cpp:test/native/test_rust_geometry.cpp`, recorded); `cech_dcech_cpp_oracle.rs` (`archive/cpp:test/native/test_cech.cpp`, `archive/cpp:test/native/test_delaunay_cech.cpp` and `archive/cpp:test/native/test_edge_cases.cpp`: the C++ outputs and the CGAL values, recorded; the value rule against the frozen previous builder `archive/cpp:test/native/cech_reference.hpp`, recorded; the properties, ported) |
| `archive/cpp:test/native/coupled_alpha_2d.hpp` (an oracle from 2026-10-15 to 2026-10-16; the module runs the Rust port) | `coupled_alpha.test.mjs` (analytic values, the survivor sub-complex against the weighted alpha builder, the CL(4) ladder), `coupled_alpha_fixtures.test.mjs` (84 calls recorded from the C++ builder, bit for bit) | `coupled_alpha_properties.rs` holds the independent oracles of `archive/cpp:test/native/test_coupled_alpha.cpp`, ported (disk/halfspace arrangement feasibility for every subset, F2 image ranks against the Čech backend); `coupled_alpha.rs` (the binary128 outputs, recorded) |
| `archive/cpp:test/native/delaunay_cech.hpp` (an oracle from 2026-10-15 to 2026-10-16; the module runs `rust/tda-core/src/alpha/delaunay_cech.rs`) | `alpha_dcech_oracle.test.mjs`, `delaunay_cech.test.mjs` (against the full Čech complex and GUDHI's `DelaunayCechComplex`) | `alpha_dcech_fixtures.rs`; `cech_dcech_cpp_oracle.rs` (the properties of `archive/cpp:test/native/test_delaunay_cech.cpp`, ported, with the C++ filtration digests recorded); GUDHI fixture generator `scripts/generate_delaunay_cech_oracle.py` |
| `archive/cpp:test/native/ellipsoid_cech.hpp` (an oracle from 2026-10-15 to 2026-10-16; the module runs its Rust port, `rust/tda-core/src/ellipsoid/cech.rs`) | `ellipsoid_cech.test.mjs`, `ellipsoid_cech_oracle.test.mjs` (the C++ builder's outputs, recorded before the port) | `ellipsoid_cech_cpp_properties.rs` (the 19 checks of `archive/cpp:test/native/test_ellipsoid_cech.cpp`, ported); `ellipsoid_cech_engine.rs` (the native differential's outputs, recorded) |
| `archive/cpp:test/native/ellipsoid_complex.hpp` (an oracle from 2026-10-15 to 2026-10-16; the module runs its Rust port, `rust/tda-core/src/ellipsoid`) | `ellipsoid.test.mjs`, `ellipsoid_oracle.test.mjs` (the C++ builder's outputs, recorded before the port) | `ellipsoid_cpp_properties.rs` (the checks of `archive/cpp:test/native/test_ellipsoid.cpp`, ported, against the reference-implementation and ellphi values moved to `fixtures/ellipsoid/reference_oracles.txt`; fixture generator `fixtures/ellipsoid/gen_ellipsoid_fixture.py`); `ellipsoid_pair_cpp_oracle.rs` and `ellipsoid_engine_fixtures.rs` (the native differential's outputs, recorded); the eigensolver checks in `src/ellipsoid/linalg_cpp_tests.rs` |
| `archive/cpp:test/native/kdtree.hpp` (an oracle from 2026-10-15 to 2026-10-16; the module runs `rust/tda-core/src/geometry/kdtree.rs`) | `cech_witness.test.mjs`, `witness.test.mjs`, `witness_voc.test.mjs` (through the witness builder's nearest landmarks, dims 2-3, more than 64 landmarks) | `geometry_witness_cpp.rs` (the differential, recorded); `geometry_witness_properties.rs` (the 23 tests of `archive/cpp:test/native/test_kdtree.cpp`, ported); the lazy witness rows against the full sorted table in `src/geometry/witness.rs`. No WASM export of its own. |
| `archive/cpp:test/native/kfold_cover.hpp` (an oracle from 2026-10-15 to 2026-10-16; the module runs its Rust port, `rust/tda-core/src/kfold`) | `kfold.test.mjs`, `kfold_port_oracle.test.mjs` (168 cases recorded from the C++ builder before the Rust port) | `kfold_cpp_builder.rs` (1,398 builds of this C++, recorded, among them the cases of `archive/cpp:test/native/test_kfold.cpp` and the differential `archive/cpp:test/native/test_rust_kfold.cpp`; the builds the Rust answers differently on purpose since 2026-10-16 are listed in its `DELIBERATE`); `kfold_exact_reference.rs` (the builder against an exact reference written from the definition, on degenerate lattices); `kfold_native_ports.rs` (the rest of `archive/cpp:test/native/test_kfold.cpp` and the cases of `archive/cpp:benchmarks/rust_kfold/bench.cpp`, recorded or ported); `kfold_rhomboidtiling.rs` (the rhomboidtiling oracle data); its exact signs (`rust/tda-core/src/triangulation/exact.rs`) against Geogram's recorded ones in `triangulation_geogram.rs` |
| `archive/cpp:test/native/regular_triangulation.hpp` (in `src/geom/` until 2026-10-16, no longer compiled into the module) | `global_module.test.mjs` (each alpha / k-fold / Delaunay–Čech / Čech entry point as an engine's first call, with a global `module`: issue #21, when they reached Geogram's initialization) | It was argument plumbing for the C++ oracles over the Rust triangulations (`rust/tda-core/src/triangulation`, their own `cargo test` suite). The properties of `archive/cpp:test/native/test_delaunay.cpp`: `triangulation_native.rs`, ported; `triangulation_geogram.rs` (against the recorded outputs of the Geogram path it replaced); through WASM, `test/triangulation_oracle.test.mjs`. |
| `archive/cpp:test/native/sampling.hpp` (an oracle from 2026-10-15 to 2026-10-16; the module runs `rust/tda-core/src/geometry/sampling.rs`) | `cech_witness.test.mjs` (through the witness complex) | `geometry_witness_cpp.rs` (the differential, and `archive/cpp:test/native/test_witness_fast.cpp` landmark for landmark against the frozen copy in `archive/cpp:test/native/witness_reference.hpp`, recorded); `geometry_witness_properties.rs` (the 8 tests of `archive/cpp:test/native/test_sampling.cpp`, ported). No WASM export; WASM-visible only as farthest-point landmark selection inside `witness.test.mjs`, `witness_voc.test.mjs` and `sampling_regression.test.mjs` (all through `witnessComplex`). |
| `archive/cpp:test/native/spheres.hpp` (an oracle from 2026-10-15 to 2026-10-16; the module runs the power sphere of `rust/tda-core/src/geometry/power_sphere.rs`) | `cech_witness.test.mjs` (through alpha and k-fold) | `spheres_native.rs` (`archive/cpp:test/native/test_spheres.cpp`, ported; `archive/cpp:test/native/test_power_sphere_fast.cpp`, recorded); `geometry_witness_cpp.rs` (the differential, recorded) |
| `archive/cpp:test/native/spheres_nd.hpp` (an oracle from 2026-10-15 to 2026-10-16; the module runs `rust/tda-core/src/geometry/ball.rs`) | `cech_witness.test.mjs`, `cech.test.mjs` (via `cechComplex`) | `geometry_witness_cpp.rs` and `cech_dcech_cpp_oracle.rs` (the C++ balls, recorded) |
| `archive/cpp:test/native/volume_optimal_cycle.hpp` (an oracle from 2026-10-15 to 2026-10-16; the module runs its Rust port, `rust/tda-core/src/voc`) | `volume_optimal.test.mjs`, `volume_optimal_regression.test.mjs`, `volume_optimal_exhaustive.test.mjs`, `witness_voc.test.mjs` (oracle recorded from the build before the 2026-10-05 rewrite), `volume_optimal_oracle.test.mjs` (oracle recorded from the C++ engine before the Rust port) | `src/voc/tests.rs` (the hand-made cases of `archive/cpp:test/native/test_volume_optimal.cpp`); `archive/cpp:test/native/test_volume_optimal_fast.cpp` and the native differential are covered by `witness_voc.test.mjs` and `volume_optimal_oracle.test.mjs` (recorded). Experimental; scope in `VOLUME_OPTIMAL_CYCLE.md`. |
| `archive/cpp:test/native/wing_complex.hpp` (an oracle from 2026-10-15 to 2026-10-16; the module runs its Rust port, `rust/tda-core/src/wing`) | `wing.test.mjs`, `wing_geometric_regression.test.mjs`, `wing_oracle.test.mjs` (oracle recorded from the C++ builder before the Rust port) | `wing_oracles_from_native.rs` (the 31 tests of `archive/cpp:test/native/test_wing.cpp`, ported); `wing_differential.rs` (the native differential's outputs, recorded). Written from the paper; no external reference code. |
| `archive/cpp:test/native/witness_complex.hpp` (an oracle from 2026-10-15 to 2026-10-16; the module runs `rust/tda-core/src/geometry/witness.rs`) | `cech_witness.test.mjs`, `witness.test.mjs`, `witness_voc.test.mjs` (oracle recorded from the build before the 2026-10-05 rewrite, and a brute force of the definition, `fixtures/witness_voc/reference.mjs`), `no_gudhi.test.mjs`, `python_oracles.test.mjs` | `geometry_witness_cpp.rs` (the differential; the CGAL-binary values of `archive/cpp:test/native/witness_fixture.hpp`; `archive/cpp:test/native/test_witness_fast.cpp` against the frozen pre-rewrite copy, recorded); `geometry_witness_properties.rs` (the properties of `archive/cpp:test/native/test_witness.cpp`, ported). Weak witness only. |

`.mjs` tests `await load()` before their first call; the loaded module is
shared by every test in the process, so a test that calls `unload()` loads it
again before the tests after it run.
