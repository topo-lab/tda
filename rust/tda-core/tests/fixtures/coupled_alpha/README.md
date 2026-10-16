# Coupled alpha fixtures: the C++ builder's output

These files hold what the C++ coupled alpha builder (`archive/cpp:test/native/coupled_alpha_2d.hpp`
at `c1dc2de7`, `archive/cpp:test/native/coupled_alpha_2d.hpp` from the Rust port to
2026-10-16, `archive/cpp:test/native/coupled_alpha_2d.hpp` since; the Emscripten
drivers of `archive/cpp:test/native/coupled_alpha_oracle/` named below are on that branch
too)
computed in the Emscripten module, where its `long double` is IEEE binary128.
`rust/tda-core/tests/coupled_alpha.rs` checks the Rust port against them
natively, and `test/coupled_alpha_fixtures.test.mjs` checks the module.

## `cases.txt`

84 calls of `coupledAlphaComplex` through the public API of
@topolab/tda-wasm 0.3, 169 KB, written by `generate.mjs` from a release build
of main at `c1dc2de7` (Emscripten 4.0.15, rustc 1.98.1, Node 24.4.0):

- the shapes of `test/coupled_alpha.test.mjs` (a square around its centre,
  an equilateral triangle with a cutoff), one point, coincident points of one
  and of two colours (with cutoff 0), −0 and +0, five collinear points, a
  3 × 3 grid, eight cocircular points, two hexagon rings in dimensions 3, 1
  and 0;
- 60 seeded clouds of 2 to 14 points, six of each kind: uniform, scaled by
  10^−30 to 10^30, a 4 × 4 integer grid, near-collinear (offsets 1e-4 to
  1e-15), near-cocircular (1e-9), duplicates 1 to 3 ulps apart, parallel
  rows, a 1e-7 cluster with far points, translated by 1e8, and at 1e-150;
  every fourth with a finite cutoff;
- 24 uniform points in dimension 3 (the largest input);
- the refusals: a squared birth beyond the double range (the engine's
  `Error`), the same input under a cutoff (no refusal), and the TypeScript
  checks (25 points, a colour 0.5, a negative cutoff, dimension 4, a NaN
  coordinate, no points).

77 complexes with 5,154 simplices, 7 refusals. Per case: `points` and
`cutoff` as 16-digit hexadecimal bit patterns, `colors`, `maxdim`, then either
`vertices`, `offsets` and `values` (hexadecimal bits) as the API returned
them, or `error <JavaScript type> <message>`.

Re-record only from a build of the C++ builder, never from the build under
test:

```sh
git worktree add ../wt-c1dc2de7 c1dc2de7 && cd ../wt-c1dc2de7
npm ci && npm run build:ts && npm run build:wasm
node <this folder>/generate.mjs dist "tda-wasm c1dc2de7 (main), npm run build:wasm (release) && npm run build:ts"
```

## `binary128_ops.txt`

6,720 binary128 operations, 701 KB: 80 operand pairs of each operation and
operand class that `examples/coupled_alpha_differential.rs ops-gen` draws
(seed 20261015, 2,000,000 per operation), with the result
`archive/cpp:test/native/coupled_alpha_oracle/ops_driver.c` computed in Emscripten,
linked as the module was. One line per operation: name, operand a, operand
b, result, each 32 hexadecimal digits. Operations: `add`, `sub`, `mul`,
`div`, `sqrt`, `hypot` (musl's `hypotl`), `from_f64`, `to_f64` (the double's
bits in the low 64), `compare` (bits: <, ==, >, <=, >=, unordered), `fabs`,
`isfinite`. Classes include rounding ties, cancellation, exponent gaps of 0
to 130, carries with a sticky bit, subnormal operands and results (products
near a halfway point among them), results near overflow, NaN, ±∞ and ±0. Written by `archive/cpp:test/native/coupled_alpha_oracle/run.sh` followed by
`coupled_alpha_differential ops-sample <work>/ops.bin <work>/ops.oracle.out binary128_ops.txt 80`.
