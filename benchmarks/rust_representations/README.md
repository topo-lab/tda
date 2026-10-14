# Rust representations: migration checks

Baseline: main `0657e6e6`, whose module runs the C++ landscape kernel
(`src/geom/landscape.hpp`), the C++ image loop of `persistenceImageFlat`
(`src/persistent_cohomology.cpp`) and the TypeScript Betti numbers and curves
(`src/diagram.ts`). Engine under test: `rust/tda-core/src/representations`
on this branch, through `rust/tda-core-c/src/representations.rs`. No external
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
cargo build --manifest-path rust/Cargo.toml -p tda-core-c --release --locked
clang++ -std=c++20 -O2 -ffp-contract=off benchmarks/rust_representations/differential.cpp \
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

`differential.cpp` (seed `0x7e9a11`) draws, per case, one landscape call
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

