# k-fold cover fixtures

The C++ files named below (`archive/cpp:test/native/…`, `archive/cpp:benchmarks/rust_kfold/bench.cpp`,
`archive/cpp:rust/tda-core-c`) are on the branch `archive/cpp` (tag
`archive/cpp-2026-10-16`) since 2026-10-16; read them there as
`archive/cpp:<path>`.

| file | oracle | written by | checked by |
|---|---|---|---|
| `cpp_builder.tsv` | the C++ builder `archive/cpp:test/native/kfold_cover.hpp` (1,398 builds) | `archive/cpp:test/native/record_kfold_fixture.cpp` | `../../kfold_cpp_builder.rs` |
| `cpp_native_extra.tsv` | the same C++ builder on the inputs of `archive/cpp:test/native/test_kfold.cpp` that `cpp_builder.tsv` does not hold and the cases of `archive/cpp:benchmarks/rust_kfold/bench.cpp` (25 builds of 10 clouds, 3.1 million simplices: the equatorial tie cloud, the Delaunay-1 pruning cloud, the weight-shift cloud, the k = 1 alpha cloud, uniform 200/1000/3000/100 points, a jittered FCC packing, 40 near-spherical points) | `archive/cpp:test/native/record_kfold_native_extra.cpp`, 2026-10-16, base commit 9bbbef70, `clang++ -std=c++17 -O1 -ffp-contract=off` linked with `archive/cpp:rust/tda-core-c` | `../../kfold_native_ports.rs` |
| `rhomboidtiling.txt` | geoo89/rhomboidtiling (CGAL, exact arithmetic; used as a fixture generator only, never vendored) | `gen_kfold_fixture.py` (beside this file; `archive/cpp:test/native/` until 2026-10-16); a byte-for-byte copy of `archive/cpp:test/native/kfold_fixture.txt` (git blob `e27725559295d82c1d6880d70f54f52f8094a69e`), copied 2026-10-16 so that it outlives `test/native` | `../../kfold_rhomboidtiling.rs` |

Do not edit these files. Re-record a C++ fixture only from the C++ builder
(it is on the branch `archive/cpp` since `test/native` left main on 2026-10-16), and
`rhomboidtiling.txt` only from rhomboidtiling with 17 significant digits.

Report 36 (2026-10-17, issue #77) re-records exact translations and exact
subset lifts: 101 `cpp_builder.tsv` build lines (15 further deliberate
expectations in its test), and six `cpp_native_extra.tsv` lines. Every old
line remains under `# before`. `kfold_exact_recordings.rs` checks 27 changed
complex/value cases against exact enumeration or exact regularity; the two
integer clouds with different valid tie triangulations are also checked
against the complete rational mosaic/radius reference. The rhomboidtiling
fixture is unchanged.
