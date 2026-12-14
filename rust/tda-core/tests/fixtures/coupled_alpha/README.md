# Coupled alpha fixtures

Recorded outputs of the coupled alpha builder, computed in IEEE binary128.
`rust/tda-core/tests/coupled_alpha.rs` checks the Rust builder against them
natively, and `test/coupled_alpha_fixtures.test.mjs` checks the module.

## `cases.txt`

84 calls of `coupledAlphaComplex` through the public API, written by
`generate.mjs`. Lines beginning with `# before` keep earlier results for
comparison in both `cases.txt` and `differential.txt`.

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
- the refusals: a squared birth beyond the double range with and without
  a cutoff (both `RangeError`), and the TypeScript
  checks (25 points, a colour 0.5, a negative cutoff, dimension 4, a NaN
  coordinate, no points).

76 complexes with 5,152 simplices, 8 refusals. Per case: `points` and
`cutoff` as 16-digit hexadecimal bit patterns, `colors`, `maxdim`, then either
`vertices`, `offsets` and `values` (hexadecimal bits) as the API returned
them, or `error <JavaScript type> <message>`.

## `binary128_ops.txt`

6,720 binary128 operations, 701 KB: 80 operand pairs of each operation and
operand class that `examples/coupled_alpha_differential.rs ops-gen` draws
(seed 20261015, 2,000,000 per operation), with the recorded binary128 result. One line per operation: name, operand a, operand
b, result, each 32 hexadecimal digits. Operations: `add`, `sub`, `mul`,
`div`, `sqrt`, `hypot` (musl's `hypotl`), `from_f64`, `to_f64` (the double's
bits in the low 64), `compare` (bits: <, ==, >, <=, >=, unordered), `fabs`,
`isfinite`. Classes include rounding ties, cancellation, exponent gaps of 0
to 130, carries with a sticky bit, subnormal operands and results (products
near a halfway point among them), results near overflow, NaN, ±∞ and ±0.
