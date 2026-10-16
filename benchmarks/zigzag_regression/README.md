# Zigzag parsing investigation, 2026-10-17

Branch `perf/zigzag-regression`, base `54c731cd`. Changes are uncommitted:
Git cannot create the parent repository's `.git/worktrees/wt-tda-zigzag/index.lock`
in this sandbox. The coordinator runs ci-local; it was deliberately not run here.

## Findings and attribution limit

The public operation-list wrapper is identical in the supplied Emscripten
build and this checkout. Both serialize operations into Float64Array records.
Emscripten copies those into a C++ vector, calls the same Rust
`zigzag_persistence` through its C ABI, concatenates the result arrays, and
copies slices into JS. wasm-bindgen copies the records into wasm, calls
`api::zigzag` -> the same Rust function directly, and copies its two result
vectors into JS typed arrays. Both compute the same cone and reduction.
`api::zigzag` moves the vectors; it does not clone the operation list.

A fully warmed interleaved comparison did **not** reproduce the historical
0.943x/0.970x regression. Before modification, flat-call medians were
181.8 vs Emscripten 180.9 microseconds without values and 186.3 vs 186.8
with operation-index values. Public calls were also approximately equal.
Those early probes used operation-index values; the retained final runs below
use the benchmark's window-value pattern. Therefore the historical gap's
cause remains unproven. Do not describe either fix as proof that the binding
switch caused those extra instructions or allocations: the old Rust engine
had the same parser. Code layout, JIT state and sampling remain possible
contributors, not established explanations.

V8 `--cpu-prof` on 40,000 flat calls was dominated by a single inlined wasm
function in each module (function 646 in baseline bindgen, 1015 in Emscripten).
The baseline profile had only 64 samples directly in `passArrayF64ToWasm0`,
versus 3,671 in the largest node for wasm function 646. This locates
most sampled work inside wasm; it does not distinguish parser from reduction
inside that inlined function. The profiles and early exploratory probes were
not kept. Native hardware instruction counts
below use Darwin rusage, independent of V8 sampling.

## Changes, separately measured

1. `ZigzagOps::from_records` previously grew five operation columns from empty
   independently. Reserve `records.len()/5` elements (an upper bound on the
   operation count), plus the offset sentinel. This avoids growth and copying.
   Boundary storage and the rest of the engine are unchanged. The allocation
   regression was red first: **55** allocation/reallocation calls for 2,235
   vertex records versus a bound of six; after reservation it makes **five**.
2. Replace `floor` plus lower/upper range tests for each integer field with
   one saturating `f64 -> i32 -> f64` round trip. Only exact i32 values compare
   equal, including signed zero. NaNs, infinities, fractions, subnormals and
   values outside i32 remain refused with the original text and check order.
   A boundary acceptance/refusal test passed before this change; it and the
   existing fixtures pass afterward.

Native retired instructions per complete `zigzag_persistence` call, including
parsing, allocation, reduction, result construction and destruction:

| Revision | Without values, run 1 / run 2 | With values, run 1 / run 2 |
|---|---:|---:|
| Base | 2,378,482 / 2,378,076 | 2,447,853 / 2,447,442 |
| Reservations only | 2,321,467 / 2,321,214 | 2,391,369 / 2,390,542 |
| Both changes | 2,291,989 / 2,292,113 | 2,361,231 / 2,361,322 |

Reservations remove about 2.3–2.4%; round-trip checks remove a further
1.2–1.3%. Combined reduction is 3.5–3.6%. Raw batch min/max are retained in
`native-*.txt`. This is an instruction-count claim, not native timing.

## Wasm measurements

Apple M2 Ultra, macOS arm64, Node 24.4.0; Rust 1.98.1,
wasm-bindgen 0.2.128, Binaryen 132, repository release build flags.
Single process, one thread, 300 warmup calls per implementation and scope,
15 alternating forward/reverse rounds, 200 calls per batch. Results compared
with `assert.deepEqual` before timing (including ordering and every output
array); returned objects are dropped. No forced GC in these final runs.
The native probe warms 100 calls and counts seven batches of 2,000 calls;
it ran base/reserved/final, then final/reserved/base, using
`proc_pid_rusage(RUSAGE_INFO_V4).ri_instructions`. Counter reads are included.

Input is the retained `unified-bench/inputs/zigzag_zz_n100.bin`: the original
2,235 operations, 100 points, window 20, radius 0.3, maximum 230 live cells.
That retained file has zero filtration fields. The original separate
filtration file and unified-benchmark checkout are no longer present.
Reconstruct the window values by incrementing at each insert/remove phase
transition: all 80 nonempty removal/insertion phases are present, yielding
160 transitions. This follows `test/fixtures/zigzag_filtrations.mjs`'s
`windowZigzag`; the value output has the original report's [1, 0, 379] bars.
It is a reconstruction, not a byte comparison with the missing value file.

Load gates: three consecutive one-minute loads 4.72 in run 1 and 4.58 in run 2;
each scope/round rechecked load, observed ranges 4.72–4.82 and 4.58–4.68.
`sysctl` is denied in this sandbox; `uptime` supplies the same one-minute
load average. Exploratory runs during a later load spike above six were
discarded and are not included below.

Microseconds per call, medians of batches (base -> both changes; Emscripten
in parentheses):

| Scope | Run 1 | Run 2 |
|---|---:|---:|
| Flat, no values | 181.89 -> 177.46 (180.78) | 182.27 -> 180.21 (185.60) |
| Public, no values | 303.94 -> 298.70 (304.12) | 307.11 -> 298.61 (307.91) |
| Flat, values | 187.77 -> 184.97 (187.86) | 185.66 -> 181.63 (190.43) |
| Public, values | 316.14 -> 312.43 (318.10) | 316.35 -> 308.21 (312.25) |

Public-call final speed-up = Emscripten / final: **1.018x / 1.031x** without
values and **1.018x / 1.013x** with values. Base-to-final public improvements
are 1.7–2.8%. Reservations alone account for most of the wall-time reduction;
the second change's wasm effect is within the per-batch spread despite
consistently reducing native instructions. Raw medians and min/max, including
reservations-only results, are in `wasm-run1.jsonl` and `wasm-run2.jsonl`.
Run 1 columns: retained final-bench wt-main, rebuilt base, reservations only,
final, Emscripten. Run 2 columns: rebuilt base, reservations only, final,
Emscripten. The retained wt-main artifact is not the missing unified build;
it is included as another reference, not substituted for that build.

Reproduce with built base/reservations/final distributions kept in separate
folders whose basename is `dist` (the generated loader references ../dist):

```sh
node benchmarks/zigzag_regression/bench.mjs records.bin before/dist reserved/dist after/dist em/dist
cargo run --manifest-path rust/Cargo.toml -p tda-core --release --example zigzag_instructions -- records.bin
```

Run the native command at each revision and save each executable before
switching revisions. `bench.mjs` refuses high load and validates the exact
2,235-operation window workload. It can also be run with Node `--cpu-prof`;
`WARM` overrides warmup calls and `GC=1` requests forced GC before each batch
(with Node `--expose-gc`). Those overrides were not used in the final runs.

## Validation and remaining work

- Before: five zigzag JS files, 92 tests pass; allocation test fails, 55 calls.
- After both changes: the same five files, 92 pass; native zigzag 13 tests
  and allocation regression one test pass. No fixture file changed.
- `cargo fmt --all --check`, targeted Clippy with `-D warnings`, JS benchmark
  syntax check and `git diff --check` pass. No full-suite/gate claim: the coordinator runs ci-local.
- GitHub PR/branch discovery was attempted but DNS/network is unavailable.
- Both source changes and the evidence are uncommitted because of the Git
  index sandbox restriction. No push, public action, or PR was attempted.
- The original unified-benchmark regression is not causally explained by
  these measurements; rerunning its exact preserved build and original
  filtration file is required for that narrower attribution.
