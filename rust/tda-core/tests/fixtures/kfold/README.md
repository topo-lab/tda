# k-fold cover fixtures

The C++ files named below (`test/native/…`, `benchmarks/rust_kfold/bench.cpp`,
`rust/tda-core-c`) are on the branch `archive/cpp` (tag
`archive/cpp-2026-10-16`) since 2026-10-16; read them there as
`archive/cpp:<path>`.

| file | oracle | written by | checked by |
|---|---|---|---|
| `cpp_builder.tsv` | the C++ builder `test/native/kfold_cover.hpp` (1,398 builds) | `test/native/record_kfold_fixture.cpp` | `../../kfold_cpp_builder.rs` |
| `cpp_native_extra.tsv` | the same C++ builder on the inputs of `test/native/test_kfold.cpp` that `cpp_builder.tsv` does not hold and the cases of `benchmarks/rust_kfold/bench.cpp` (25 builds of 10 clouds, 3.1 million simplices: the equatorial tie cloud, the Delaunay-1 pruning cloud, the weight-shift cloud, the k = 1 alpha cloud, uniform 200/1000/3000/100 points, a jittered FCC packing, 40 near-spherical points) | `test/native/record_kfold_native_extra.cpp`, 2026-10-16, base commit 9bbbef70, `clang++ -std=c++17 -O1 -ffp-contract=off` linked with `rust/tda-core-c` | `../../kfold_native_ports.rs` |
| `rhomboidtiling.txt` | geoo89/rhomboidtiling (CGAL, exact arithmetic; used as a fixture generator only, never vendored) | `gen_kfold_fixture.py` (beside this file; `test/native/` until 2026-10-16); a byte-for-byte copy of `test/native/kfold_fixture.txt` (git blob `e27725559295d82c1d6880d70f54f52f8094a69e`), copied 2026-10-16 so that it outlives `test/native` | `../../kfold_rhomboidtiling.rs` |

Do not edit these files. Re-record a C++ fixture only from the C++ builder
(it is on the branch `archive/cpp` since `test/native` left main on 2026-10-16), and
`rhomboidtiling.txt` only from rhomboidtiling with 17 significant digits.
