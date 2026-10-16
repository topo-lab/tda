# Rust representations: migration checks

> Since 2026-10-16 the C++ harness of this record (`archive/cpp:benchmarks/rust_representations/differential.cpp`) and the C++
> it compared with (test/native, archive/cpp:rust/tda-core-c) are on the branch
> `archive/cpp` (tag `archive/cpp-2026-10-16`): `git show
> archive/cpp:benchmarks/rust_representations/<file>`. Main keeps its recorded outputs:
> `rust/tda-core/tests/fixtures/representations_cpp/cases.txt` (4,000 landscape and 4,000 image cases of its generator, recorded from the C++; `rust/tda-core/tests/representations_cpp_oracle.rs`). The record below is as of its date.

Baseline: main `0657e6e6`, whose module runs the C++ landscape kernel
(`archive/cpp:test/native/representations_reference.hpp`), the C++ image loop of `persistenceImageFlat`
(historical `src/persistent_cohomology.cpp`) and the TypeScript Betti numbers and curves
(`src/diagram.ts`). Engine under test: `rust/tda-core/src/representations`
on this branch, through `archive/cpp:rust/tda-core-c/src/representations.rs`. No external
algorithm is compiled.

## Reproduce

From the worktree, build the baseline in an isolated clone, not in another
working checkout:

```sh
git clone --no-hardlinks --no-checkout . /tmp/repr-before
git -C /tmp/repr-before checkout --detach 0657e6e6
# Emscripten 4.0.15, Rust 1.98.1, Node 24.
(cd /tmp/repr-before && npm ci && npm run build:ts && npm run build:wasm)
npm ci && npm run build:ts && npm run build:wasm

# Native differential: the Rust port against the C++ (both call the same exp and pow).
git switch archive/cpp
cargo build --manifest-path rust/Cargo.toml -p tda-core-c --release --locked
clang++ -std=c++20 -O2 -ffp-contract=off archive/cpp:benchmarks/rust_representations/differential.cpp \
  rust/target/release/libtda_core_c.a -o /tmp/repr-differential
/tmp/repr-differential 200000 > benchmarks/rust_representations/differential-native-results.json

# WebAssembly differential: the two packages through the public API.
node benchmarks/rust_representations/differential.mjs /tmp/repr-before/dist dist 100000 \
  > benchmarks/rust_representations/differential-wasm-results.json

# Speed: the Python comparison's sweep inputs (needs numpy and gudhi).
(cd benchmarks/python_comparison && python3 gen_inputs.py)
node --expose-gc benchmarks/rust_representations/benchmark.mjs /tmp/repr-before/dist dist 9 \
  > benchmarks/rust_representations/speed-results.json
```

`archive/cpp:benchmarks/rust_representations/differential.cpp` (seed `0x7e9a11`) draws, per case, one landscape call
(0 to 400 pairs, 0 to 300 grid points, levels `first..last` from 1..40, so
both the per-point buffers and the sweep run) and one image call (0 to 300
pairs, 1x1 to 65x65 pixels, bounds explicit or 'auto', sigma from 5e-324 to
1e150, weight powers from -40 to 40). Pairs mix plain, tie-grid, signed-zero,
huge (1e300), tiny (1e-300) and wide values, essential and zero-length
pairs; grids mix those values and the pairs' own ends, sorted or not. The
landscape is compared level by level with the C++ kernel, the image pixel by
pixel with the C++ loop given the bounds the Rust used, every IEEE-754 bit
(NaN included: both run natively on one machine).

`differential.mjs` (seed `0x5eed`) draws the same kinds of inputs through the
public API of both packages, plus `bettiNumbers` and `bettiCurve` on diagrams
of 0 to 3 dimensions (pairs born at +-Infinity, essential pairs, t and grid
points on the pairs' ends), and requires the same values (NaN with NaN: wasm
leaves a computed NaN's sign to the host), counts, types and refusal messages.

## Recorded outcome

Machine: Apple M2 Ultra (24 cores), Darwin 25.6.0, Node 24.4.0, Apple clang
21.0.0, shared with other work.

- **Native differential** (`differential-native-results.json`,
  2026-10-15): 200,000 landscape cases (39,674,565 values) and 200,000 image
  cases (14,339,877 pixels, 2,263,843 of them NaN by construction: an
  infinite weight times an underflowed Gaussian, or a zero distance times an
  infinite `1 / (2 sigma^2)`): no differing bit, no refusal.
- **WebAssembly differential** (`differential-wasm-results.json`,
  2026-10-15): 100,000 calls of each of the four functions; no differing
  value, count or message (1,124 image calls refused by both, with the same
  message: bounds 'auto' on a diagram without a finite pair).
- **Mutants** (applied one at a time to the Rust, native differential on
  20,000 cases): the pairs summed in reverse order, the exponent regrouped as
  `-d2 g - dy2 g`, the pixel centre computed as `ix dx + dx / 2`, pairs of
  length zero kept in the image, the tent computed from the midpoint, a rank
  of the sweep's selection reversed, an insertion stopping one slot early:
  all caught (41,271 to 504,348 differing values). Starting a pair's run at
  its birth instead of after it survives, and is equivalent: the tent there
  is 0, which neither the buffers nor the sweep count (the sweep finds its
  runs with its own search).
- **Bit-identical by construction where it can be argued**: a landscape value
  is one tent `min(t - b, d - t)` chosen as an order statistic, and a Betti
  number is a count, so neither depends on the order of the work. An image
  pixel is a sum; the port adds its terms in the C++'s order with the same
  expression, and the module links emscripten's `exp` and `pow` for C++ and
  Rust alike (`scripts/build_ph.sh` removes `compiler_builtins`' copies), so
  the WebAssembly results are the C++'s too, which the differential and the
  535 recorded cases of `test/fixtures/representations` confirm.

## Speed

`benchmark.mjs` runs the calls of the Python sweep's adapter on its inputs
(`benchmarks/python_comparison/gen_inputs.py`): `persistenceLandscape` with
`layers: 2` and `persistenceImage` (`[0, 1]^2`, sigma 0.05, weight =
persistence) at 10 to 30,000 pairs, and `bettiNumbers` and `bettiCurve` at 10 to 2,000
points. Those last two are timed both as the sweep's rows (`persistence` of
the Rips complex, then the reading) and as the reading alone on that
diagram. Node 24.4.0, one thread, 9 rounds of batches of at least 30 ms,
alternating which build goes first, outputs checked equal first. Ratio = the
medians after/before (below 1 = the port is faster).

Two runs, each started after three consecutive one-minute load averages
below 6 (`sysctl vm.loadavg`, sampled once a minute):

- `speed-results.json` (2026-10-15 03:00 to 03:02 JST): every row. Started at
  5.6. Landscape and image rows ran at 5.5 to 5.9. The Betti rows ran as
  the load rose to 9.4 (above 6 from size 50 on).
- `speed-results-run2.json` (03:09 to 03:10 JST): the image and Betti rows.
  The three samples before it were 5.25, 4.65 and 5.41. The run stayed at
  5.2 to 6.4.

| Function | Sizes | after/before (run 1) | after/before (run 2) |
|---|---|---|---|
| `persistenceLandscape` (layers 2) | 10 → 30,000 pairs | 0.82, 0.81, 0.74, 0.68, 0.58, 0.54, 0.56, 0.58 | — |
| `persistenceImage` | 10 → 30,000 pairs | 1.12, 1.09, 1.05, 1.01, 1.05, 1.01, 1.01, 1.007 | 1.12, 1.10, 1.06, 1.01, 1.06, 1.02, 1.01, 1.008 |
| `bettiNumbers`, sweep row | 10 → 2,000 points | 0.95 to 0.98 | 0.95 to 0.99 |
| `bettiCurve`, sweep row | 10 → 2,000 points | 0.95 to 0.99 | 0.94 to 1.00 |
| `bettiNumbers`, reading alone | 10 → 2,000 points | 0.88 to 0.27 | 0.91 to 0.26 |
| `bettiCurve`, reading alone | 10 → 2,000 points | 0.69 to 0.33 | 0.68 to 0.33 |

- **Landscape:** 1.2 to 1.9 times faster. One call computes both levels in one
  pass; before, it was two module calls, each sorting the grid and walking every pair.
- **Betti:** the sweep's rows are dominated by `persistence`, the same Rust
  in both builds. The reading alone is 1.1 to 3.8 times faster.
- **Image: slower, by 1 % (30,000 pairs, 65x65) to 12 % (10 pairs,
  10x10).** Both runs agree, and the rounds of each row are tight. This
  is the shipped code's cost of bit-identical sums: every term needs its own
  `exp` (separating the Gaussian into a row and a column factor would change
  the bits), and the Rust loop is the C++'s operation for operation. Two
  other loop shapes were measured through the module's export (same machine,
  load 8 to 12, not quiet): the C++'s loop transcribed literally (pixel
  centres recomputed per term) gave 1.23 to 1.27, and centres hoisted with
  the squared distances computed per term gave 1.07 to 1.12. The shipped shape hoists each
  pair's squared column distances and each row's squared row distance (the
  same doubles) and was the fastest of the three. The remaining gap is in rustc's code for the inner loop, which was not
  analysed further.

Against the Python sweep (SWEEP.md, measured on 333ecb76): the landscape and
Betti rows can only have grown, and the image rows lose up to 12 %. At 10
pairs that would turn GUDHI's 8.07x into about 7.2x, and persim's 2.04x at
10,000 pairs into about 2.0x. These are estimates from the ratios above; the
Python comparison itself was not re-run.
