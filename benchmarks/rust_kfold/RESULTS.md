# Rust k-fold cover builder against the C++ it replaced

> Since 2026-10-16 the C++ harness of this record (`archive/cpp:benchmarks/rust_kfold/bench.cpp`, `archive/cpp:benchmarks/rust_kfold/run.sh`; its `wasm` mode was
> `node bench_wasm.mjs <old dist> <new dist> [rounds]`, which stays) and the C++
> it compared with (test/native, archive/cpp:rust/tda-core-c) are on the branch
> `archive/cpp` (tag `archive/cpp-2026-10-16`): `git show
> archive/cpp:benchmarks/rust_kfold/<file>`. Main keeps its recorded outputs:
> `rust/tda-core/tests/fixtures/kfold/cpp_builder.tsv` and `cpp_native_extra.tsv` (the 12 benchmark cases; `kfold_native_ports.rs`). The record below is as of its date.

The k-fold cover builder moved from C++ (`archive/cpp:test/native/kfold_cover.hpp`, now
`archive/cpp:test/native/kfold_cover.hpp`) to Rust (`rust/tda-core/src/kfold`) on
2026-10-15. Apple M2 Ultra, macOS, Apple clang 21, Rust 1.98.1, Node 24.4.0,
Emscripten 4.0.15, the archived harness (`archive/cpp:benchmarks/rust_kfold/run.sh`).

Every run compares the outputs before it measures anything: natively every
mosaic id, simplex, value bit and diagnostic of the two builders; through
the module the complex's sha256 (every simplex and value bit), the mosaic,
the diagnostics and the Z/2 diagram of the two builds. All cases below were
equal.

## Timings

**Not measured.** The machine is shared with other agents' builds; the
one-minute load average stayed between 24 and 51 during every run of this
work (CONTEXT rule 6 needs three consecutive readings below 6). The wall-clock
modes (`archive/cpp:benchmarks/rust_kfold/run.sh native`, `archive/cpp:benchmarks/rust_kfold/run.sh wasm`) are on the archive branch for a quiet machine.

## Process counters (`archive/cpp:benchmarks/rust_kfold/run.sh counters`, 2026-10-16)

Each side of each case run alone in its own process, three times; the
smallest `instructions retired` and `cycles elapsed` of `/usr/bin/time -l`.
These count the whole process (start-up and input generation included, the
same for both sides) and are not a timing: cycles still move with cache and
memory contention from other processes, instructions much less. Both sides
call the same Rust triangulation and exact predicates; the C++ side is built
`-O3 -ffp-contract=off`, the Rust side in the release profile.

| Case | Simplices | C++ instructions (G) | Rust instructions (G) | Rust / C++ | C++ cycles (G) | Rust cycles (G) | Rust / C++ |
|---|---|---|---|---|---|---|---|
| uniform 200, k = 1 | 5,013 | 0.091 | 0.056 | 0.61 | 0.028 | 0.017 | 0.62 |
| uniform 200, k = 2 | 34,361 | 0.580 | 0.318 | 0.55 | 0.196 | 0.097 | 0.49 |
| uniform 200, k = 3 | 90,143 | 1.808 | 0.998 | 0.55 | 0.650 | 0.312 | 0.48 |
| uniform 200, k = 4 | 168,529 | 3.982 | 2.237 | 0.56 | 1.527 | 0.717 | 0.47 |
| uniform 1000, k = 1 | 27,401 | 0.405 | 0.203 | 0.50 | 0.126 | 0.056 | 0.45 |
| uniform 1000, k = 2 | 191,429 | 3.289 | 1.675 | 0.51 | 1.123 | 0.518 | 0.46 |
| uniform 1000, k = 3 | 515,357 | 10.736 | 5.567 | 0.52 | 4.045 | 1.846 | 0.46 |
| uniform 1000, k = 4 | 994,035 | 24.492 | 12.995 | 0.53 | 10.037 | 4.806 | 0.48 |
| uniform 3000, k = 2 | 593,349 | 10.566 | 5.133 | 0.49 | 3.954 | 1.538 | 0.39 |
| uniform 100, k = 8 | 273,137 | 9.883 | 6.247 | 0.63 | 3.835 | 2.209 | 0.58 |
| jittered FCC (256 points), k = 4 | 231,489 | 5.427 | 3.000 | 0.55 | 2.149 | 0.973 | 0.45 |
| 40 points on a sphere, k = 3 (exact fallback) | 8,191 | 69.668 | 22.830 | 0.33 | 15.916 | 6.137 | 0.39 |

Where the Rust saves (separate commits, each guarded by the differential):
hash lookups of rhomboids instead of bisection, table sorts on packed 128-bit
keys, simplices emitted as packed keys per dimension, and the exact
fallback's in-sphere minors computed once per quadruple. A profile of the
Rust build (1,000 points, k = 3) puts about half of the remaining samples in
the regular triangulation's exact arithmetic (`triangulation/expansion.rs`,
`delaunay3.rs`): the order-j sites form many exactly degenerate
configurations (centroids of overlapping subsets). That code is shared with
the alpha and Delaunay–Čech builders and was not changed here.
