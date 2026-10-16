# Rust zigzag migration checks

Baseline: main `333ecb76`, whose module runs the C++ zigzag engine
(`archive/cpp:test/native/zigzag_fast.hpp` reduced by `archive/cpp:test/native/twist_persistence.hpp`).
Engine under test: `rust/tda-core/src/zigzag.rs` on this branch. No external
algorithm is compiled.

## Reproduce

From the worktree, build the baseline in an isolated, ignored clone, not in
another working checkout:

```sh
mkdir -p tmp/zigzag-validation
git clone --no-hardlinks --no-checkout . tmp/zigzag-validation/before
git -C tmp/zigzag-validation/before checkout --detach 333ecb76
# Activate Emscripten 4.0.15 first; use Rust 1.98.1 and Node 24.
npm ci
npm run build
(cd tmp/zigzag-validation/before && npm ci && npm run build:ts && npm run build:wasm)
cargo build --manifest-path rust/Cargo.toml -p tda-core --release --locked
rustc --edition=2021 -C opt-level=3 -C lto=fat -C panic=abort -C codegen-units=1 \
  benchmarks/rust_zigzag/native.rs \
  --extern tda_core=rust/target/release/libtda_core.rlib \
  -L dependency=rust/target/release/deps -o tmp/zigzag-validation/rust
python3 benchmarks/rust_zigzag/build_native.py \
  tmp/zigzag-validation/before tmp/zigzag-validation
node benchmarks/rust_zigzag/differential.mjs tmp/zigzag-validation
node --expose-gc benchmarks/rust_zigzag/benchmark.mjs tmp/zigzag-validation
```

The native C++ runner extracts the baseline's operation descriptor, record
parser and monotone-value check, unchanged except for taking a vector in
place of the Emscripten input conversion. It includes the baseline's own
`archive/cpp:test/native/zigzag_fast.hpp` and reducer. It builds with Apple clang 21.0.0,
C++20, `-O3 -DNDEBUG`. The Rust runner links the release-profile core with
the release profile's settings (`opt-level = 3`, fat LTO, one codegen unit,
aborting panics). Both runners are macOS-only for timing: they read the
process's CPU cycles and retired instructions with `proc_pid_rusage`.

Input protocol: repeated frames of little-endian u64 `with_values`, u64
record count, then that many IEEE-754 doubles in the module's flat-record
layout. Output, without a repetition count: one line per frame, ordered
index and value bits in hexadecimal, or the UTF-8 error payload in
hexadecimal. With a count `n`, after one untimed call: the wall time, CPU
cycles and retired instructions per call, averaged over `n` calls.

`differential.mjs` uses seed `0x5a17a6`: 12,000 random simplicial zigzags
(3–7 vertices, up to dimension 4, distinct random 32-bit cell ids, removals
and reinsertions, shuffled boundaries, tied and increasing/decreasing
values), 12,000 mutations of them, 5,000 arbitrary record streams, then
6,000 zigzags whose ids are consecutive from a base (0, 1, -64, 1000,
-2^31 or 2^31 - 128), shuffled, with 6,000 mutations: the engine looks
those ids up in a table, the random ones in a hash map. Each is called with
and without values: 82,000 calls. It compares native Rust against native
C++, against the baseline WebAssembly module and against this checkout's
module (`dist/`).

`benchmark.mjs` uses the 19 inputs of `benchmarks/benchmark_zigzag.mjs`,
generated once from this checkout's build and handed to both builds, with
and without values. It measures the prepared-record export
(`zigzagPersistenceFlat`) and the public API in Node 24, with 3 warmups,
9 interleaved rounds (`ROUNDS`) and a batch chosen to last at least about
30 ms; and the native runners, 9 interleaved rounds of one process each.
Outputs are checked equal before timing. Wall time decides; the CPU time of
the Node process (`process.cpuUsage`) and the native CPU cycles, which do not
count time spent waiting for a core, are recorded next to it with the load
average, every sample and the medians.

## Recorded outcome

Machine: Apple M2 Ultra (24 cores), Darwin 25.6.0, Node 24.4.0, shared
with other work. WebAssembly: release mode, Emscripten 4.0.15, Rust 1.98.1.

- **Differential** (`differential-results.json`, 2026-10-12): 82,000 calls,
  41,755 diagrams and 40,245 refusals. Native Rust, the baseline module and
  this checkout's module agree on every call: pair order, every IEEE-754
  bit, every error text. Native C++ differs on 474 error texts and nothing
  else: each frame holds the negative NaN `0xfff8000000000000` in a field
  that must be an integer, and the C++ text ends `got nan` where the others
  end `got -nan`. That is how Darwin's libc spells a negative NaN
  (`std::to_string` and `printf("%f")` print `nan`; Emscripten's musl prints
  `-nan`, and so did the baseline module); the number read is the same.
- **Speed** (`speed-results.json`, 2026-10-12 01:24 to 01:29 JST, load
  average 23 falling to 16): 114 comparisons, Rust/C++ wall-time medians
  0.53 to 0.91 natively (CPU cycles 0.56 to 0.91), 0.46 to 0.80 for the
  WebAssembly export and 0.55 to 0.85 through the public API (CPU time
  0.48 to 0.80 and 0.55 to 0.86). Two earlier full runs under heavier load
  (`speed-results-run1.json`, load 113 to 47; `speed-results-run2.json`,
  load 35 to 24) had 2 and 4 wall-time medians above 1 (the API on
  1,759 and 120,696 operations; the 15,180-operation window natively,
  through the export and the API, and the API on 60,266 operations), all
  with CPU time or cycles below the C++'s in the same samples but one
  (the API on 1,759 operations in run 2, wall 0.77, CPU 1.04). Pooled over
  the three runs (27 samples a side), one median is above 1: the API on
  1,759 operations without values (0.5 ms a call), 1.22.
- An earlier run reported a native regression on the 800-point window
  without values (48.38 to 67.57 ms, Rust samples from 26.7 to 245.2 ms),
  with a Rust runner built at `opt-level=2` (`rustc -O`; the release profile
  is 3) while the load average was about 150. In these runs that row is
  0.82 (cycles 0.82). Profiled, the reduction of the cone's dimension-2
  coboundaries takes about three quarters of the time on that row and 95%
  on the 1,600-point window at 0.08, as in the C++, which reduces it the
  same way; building the copies, with a hash map of the cell ids in the
  complex, took about a tenth. The ids are now looked up in a table when
  they are dense (4 to 6% fewer cycles on that row). A merge without
  data-dependent branches for long columns was tried and dropped: 5 to 12%
  more cycles on three inputs of 120,696 to 589,528 operations.
