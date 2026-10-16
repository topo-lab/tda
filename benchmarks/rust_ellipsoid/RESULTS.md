# Rust ellipsoids and Rips-type ellipsoid complex: agreement, mutants, speed

> Since 2026-10-16 the C++ harness of this record (`archive/cpp:benchmarks/rust_ellipsoid/differential.cpp`, `archive/cpp:benchmarks/rust_ellipsoid/run.sh`) and the C++
> it compared with (test/native, archive/cpp:rust/tda-core-c) are on the branch
> `archive/cpp` (tag `archive/cpp-2026-10-16`): `git show
> archive/cpp:benchmarks/rust_ellipsoid/<file>`. Main keeps its recorded outputs:
> `test/fixtures/ellipsoid_rust/engine.txt` (`ellipsoid_engine_fixtures.rs`) and, for the pair half, `rust/tda-core/tests/fixtures/ellipsoid/cpp_pairs.txt` (`ellipsoid_pair_cpp_oracle.rs`). The record below is as of its date.

Measured on 2026-10-15 and 16 for the port of `archive/cpp:test/native/ellipsoid_complex.hpp`
and the glue's `makeEllipsoidOptions` to `rust/tda-core/src/ellipsoid`
(Apple M2 Ultra, macOS, Rust 1.98.1, Apple clang, the archived harness
built by `archive/cpp:benchmarks/rust_ellipsoid/run.sh`).

## Agreement (`archive/cpp:benchmarks/rust_ellipsoid/run.sh 100000 100000 0`)

The C++ side runs the header with its `std::hypot` redirected to the `libm`
crate's (musl's, as linked into the module); the Rust side the port through
its C ABI. "Identical" means every double as a bit pattern.

| Run | Pairs identical (refused by both) | Clouds identical | Ellipsoids fitted | Simplices | Edge cases |
|---|---|---:|---:|---:|---|
| The port (`608f3618`) | 100,000 / 100,000 (1,929) | 100,000 / 100,000 | 2,161,739 | 984,645,277 | 25 / 25 (15 refusals) |
| With the kernels by dimension and the heap (`214c977e`) | 100,000 / 100,000 (1,929) | 100,000 / 100,000 | 2,161,739 | 984,645,277 | 25 / 25 (15 refusals) |

- **Pairs:** every field of `finalize_ellipsoid` (shape, inverse, Cholesky
  factor) and of the pair solver (radius, both bounds, mu, iterations,
  converged), through `tda_probe_ellipsoid_pair`, in the six categories of
  report 03 (moderate ratios, ratios up to 1e9, floor-level axes, equal
  shapes and frames, centres 1e-8 to 1e-15 apart or equal, centres 1e6 apart
  at tolerance 1e-12 and 200 iterations), 2D and 3D alternately. 1,929
  pairs are refused by both (a shape that is not positive definite, at
  ratios near 1e9); one is unconverged in both.
- **Clouds:** the fitted ellipsoids and the Rips-type complex (or the same
  refusal kind and text) over ten categories of 10,000: uniform at scales
  1e-3 to 1e3, noisy circles and spherical shells, integer grids (ties in
  the neighbour order), collinear, coplanar or near-collinear, duplicates,
  1e4 to 1e9 from the origin, 1e-150 and 1e150 scales, clusters, and 2 to 4
  points; k from 2 to n + 3, ratios 1 to 1e7 and `'pca'`, half with a
  cutoff, simplex caps 0 to 3.
- **Edge cases:** every check (dimension, coordinate count, fewer than 2
  points, k, non-finite coordinates, ratios 0.5, NaN, Infinity, -1, 1e300,
  cutoffs, simplex caps) and the Cholesky refusal at ratio 1e8.
- **Sensitivity:** built with `-DTDADIFF_PLATFORM_HYPOT` (Apple's `hypot`
  in the C++), the same harness reports 309 of 1,000 clouds different (the
  2D fits): it sees a last-bit change.

The API oracle (`test/ellipsoid_oracle.test.mjs`, recorded from the C++
through the public API before the port) adds 110 cases, 14 of them refusals;
it passes unchanged, and `rust/tda-core/tests/ellipsoid_fixtures.rs`
replays the same file natively.

## Mutants

25 mutants applied by hand to `rust/tda-core/src/ellipsoid/mod.rs` and
`linalg.rs` at the port commit (before the optimisation commit), each run
against three layers: the unit tests (`cargo test` of the module and of its C
ABI), the Rust fixture test (the API oracle's file replayed natively) and a
short differential (`differential check 1500 4000`, against the C++). The API
layer itself (a WebAssembly build per mutant) was not run; the fixture layer
reads the same recorded file.

| Mutant | Unit | Fixtures | Differential | Survivor |
|---|---|---|---|---|
| Neighbour ties not by index | survived | survived | caught |  |
| Mean over k - 1 | caught | caught | caught |  |
| Covariance terms swapped (c[b] * c[a]) | survived | survived | survived | equivalent: multiplication is commutative and exact to round |
| 2x2 eigenvector branch at half_diff > 0 | survived | survived | survived | equivalent: at half_diff = 0 the other formula gives the opposite vector, which the sign convention flips back |
| hypot as sqrt(x*x + y*y) | survived | caught | caught |  |
| Eigen sort keeps the last of equal values | survived | caught | caught |  |
| Sign convention on the last largest entry | survived | caught | caught |  |
| Jacobi convergence 1e-32 to 1e-30 | survived | caught | caught |  |
| Jacobi at most 4 sweeps | survived | survived | survived | not equivalent in principle; no 3x3 covariance in the corpora needed a fifth sweep |
| No exact unit-ball path | survived | caught | caught |  |
| No symmetrisation | survived | caught | caught |  |
| Cholesky accepts a zero pivot | caught | caught | caught |  |
| No warm start (mu0 = 1/2) | survived | caught | caught |  |
| Illinois factor 0.5 to 0.6 | survived | caught | caught |  |
| Probe guard 0.01 to 0.02 | survived | caught | caught |  |
| Tangent bound by max | survived | caught | caught |  |
| Value from the upper end | survived | caught | caught |  |
| Convergence test strict (<= to <) | survived | survived | caught |  |
| Pruning bound at equality (> to >=) | survived | survived | survived | not equivalent: needs 2|v| / support equal to the cutoff to the bit |
| Cutoff strict (<= to <) | survived | survived | caught |  |
| Coincident centres not detected | survived | survived | survived | equivalent: v = 0 makes the warm start 1/2 and g' = 0 there, so the solver returns radius 0, mu 1/2, 0 iterations, as the shortcut does |
| Zero cutoff taken as a cutoff | survived | caught | caught |  |
| pca floor by f64::max | survived | survived | survived | equivalent: no NaN reaches it |
| Back substitution reads y for x | survived | caught | caught |  |
| Checks reordered (k before dimension) | survived | survived | survived | equivalent through every entry point: entry_options checks k before validate runs (the mutant disables validate's k check) |

18 of 25 are caught by at least one layer. Of the 7 survivors, 5 are
equivalent (argued in the table) and 2 change the result only on inputs that
hit a comparison exactly at its threshold, which none of the 100,000 random
and degenerate cases did.


## The committed engine fixture (2026-10-16)

Review 17 (E1, E2) found that the engine's own refusal texts (which the
TypeScript checks keep from the API) and several thresholds were pinned only
by this differential, which needs the C++ and leaves main with it.
`differential record 40` wrote `test/fixtures/ellipsoid_rust/engine.txt`
from the C++ (musl's `hypot`, the old glue): 40 seeded clouds from each of
the ten categories (simplex cap at most 2), 6 grids of balls cut at a grid
distance (where the pruning bound equals the birth), 40 seeded clouds cut
exactly at one of their edge values, and the 25 edge cases; per case the
fit and the complex, each a 64-bit FNV-1a hash of every output's bits and a
count, or the refusal's kind and text (16 of each).
`rust/tda-core/tests/ellipsoid_engine_fixtures.rs` replays it without the
C++.

The same 25 mutants (on the optimised code; the neighbour-tie mutant now
flips the heap's index comparison) against that test alone:

| Mutant | `ellipsoid_engine_fixtures` |
|---|---|
| Neighbour ties not by index | caught |
| Mean over k - 1 | caught |
| Covariance terms swapped (c[b] * c[a]) | survived |
| 2x2 eigenvector branch at half_diff > 0 | survived |
| hypot as sqrt(x*x + y*y) | caught |
| Eigen sort keeps the last of equal values | caught |
| Sign convention on the last largest entry | caught |
| Jacobi convergence 1e-32 to 1e-30 | caught |
| Jacobi at most 4 sweeps | survived |
| No exact unit-ball path | caught |
| No symmetrisation | caught |
| Cholesky accepts a zero pivot | caught |
| No warm start (mu0 = 1/2) | caught |
| Illinois factor 0.5 to 0.6 | caught |
| Probe guard 0.01 to 0.02 | caught |
| Tangent bound by max | caught |
| Value from the upper end | caught |
| Convergence test strict (<= to <) | caught |
| Pruning bound at equality (> to >=) | caught |
| Cutoff strict (<= to <) | caught |
| Coincident centres not detected | survived |
| Zero cutoff taken as a cutoff | caught |
| pca floor by f64::max | survived |
| Back substitution reads y for x | caught |
| Checks reordered (k before dimension) | survived |

19 of 25 fail the committed test, among them every mutant the
differential caught and "pruning bound at equality", which no layer caught
before. The 6 survivors are the equivalent ones of the table above
plus "Jacobi at most 4 sweeps", which no corpus reaches.

## Speed

**Not measured.** The `time` mode of `archive/cpp:benchmarks/rust_ellipsoid/differential.cpp` (C++ and Rust in
alternating rounds on the same inputs, outputs checked identical first) and
`wasm_ab.mjs` (the old and the new module through the API) need a quiet
machine: three consecutive one-minute load averages below 6. The one-minute
load average stayed between 20 and 48 from 22:56 on 2026-10-15 to 00:30 on
2026-10-16, so no timing is published.

Runs made anyway under that load, as a check for a slowdown and not as
measurements: through the API, the first port (`608f3618`) was slower than
the C++ module on the 2D inputs in two runs of 15 rounds each (fit of 2,000
points, and the edges of 600 points), natively it was not. That is the
reason for `214c977e` (the kernels, the pair solver and the pair phase
specialised by dimension; the k nearest neighbours from a bounded heap),
which is guarded by the 100,000-pair and 100,000-cloud run above (identical)
and the API fixtures. After it, the same runs showed no input slower than
the C++. A quiet-machine measurement is still owed.
