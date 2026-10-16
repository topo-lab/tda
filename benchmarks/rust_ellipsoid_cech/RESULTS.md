# Rust ellipsoidal Čech complex: agreement, mutants, speed

> Since 2026-10-16 the C++ harness of this record (`archive/cpp:benchmarks/rust_ellipsoid_cech/differential.cpp`, `archive/cpp:benchmarks/rust_ellipsoid_cech/run.sh`) and the C++
> it compared with (test/native, archive/cpp:rust/tda-core-c) are on the branch
> `archive/cpp` (tag `archive/cpp-2026-10-16`): `git show
> archive/cpp:benchmarks/rust_ellipsoid_cech/<file>`. Main keeps its recorded outputs:
> `test/fixtures/ellipsoid_rust/cech_engine.txt` (`rust/tda-core/tests/ellipsoid_cech_engine.rs`). The record below is as of its date.

Measured on 2026-10-16 for the port of `archive/cpp:test/native/ellipsoid_cech.hpp` to `rust/tda-core/src/ellipsoid/cech.rs`
(Apple M2 Ultra, macOS, Rust 1.98.1, Apple clang, the archived harness
built by `archive/cpp:benchmarks/rust_ellipsoid_cech/run.sh`: `-O3 -ffp-contract=off`, the C++ header's `hypot` taken
from the `libm` crate through `tda_probe_libm_hypot`).

## Agreement (`archive/cpp:benchmarks/rust_ellipsoid_cech/run.sh 100000 10000 0`)

"Identical" means every double as a bit pattern, every vertex id, offset and
dimension, the order of the complex, and every refusal's kind and message.

| Set | Cases | Identical | Notes |
|---|---:|---:|---|
| MIR families (1 to 8 members; 17, refused), d = 2 and 3, eight categories of 12,500: generic, near-coincident centres (1e-8 to 1e-15 apart), coincident centres, translations by 1e6 to 1e9, 1e-150 and 1e150 scales, ratios up to 1e6, tolerance 1e-13 with 400 iterations, families up to 8 | 100,000 | 100,000 | every field of the certificate (radius, both bounds, witness, 16 weights, family size, iterations, converged); 95 refused by both, 11,672 unconverged in both, 49,487 through the (d+1)-subset reduction |
| Whole complexes: the cloud generator of `benchmarks/rust_ellipsoid` (uniform at random scales, noisy circles and spheres, integer grids with ties, collinear, coplanar or near-collinear, duplicates, translations by 1e4 to 1e9, 1e-150 and 1e150 scales, clusters, 2 to 4 points), ratios 1 to 1e7 and 'pca', `maxSimplexDim` 0 to 5 (about 1,650 each), cutoffs on and off; the old entry point (C++ builder, values halved, the core's explicit complex) against `tda_ellipsoid_cech_complex` | 10,000 | 10,000 | 258,901,727 simplices, 257,312,154 of dimension 2 or more; 3 refusals (the Cholesky `Error`), same text |
| Argument edge cases (`benchmarks/rust_ellipsoid`'s list: dimensions 0, 1, 4, -3, ragged and short inputs, k 1, 0, -5, NaN and infinite coordinates and ratios, cutoffs -1, NaN, inf, 1e-300; plus `maxSimplexDim` -1, 15, 16, 1000) | 29 | 29 | 19 refusals, same kind and message |

The table holds for both versions of the builder: the verbatim port with its
own clique expansion (commit "Port the ellipsoidal Čech complex …") and the
version on the shared `geometry::nerve` enumerator (commit "Build the
ellipsoidal Čech nerve …"); each ran the full set above (about 3.5 hours each
on the loaded machine). The buffer-reuse optimisation was re-checked on
100,000 families and 2,000 complexes (40,197,064 simplices): identical.

Sensitivity: built with `-DTDADIFF_PLATFORM_HYPOT` (the C++ takes Apple's
`hypot`), 186 of the first 1,000 complexes differ, so the check does see a
last-bit change in the 2D fits.

The API oracle (`test/ellipsoid_cech_oracle.test.mjs`, 67 cases recorded from
the C++ module before the port, every value as bits) passes unchanged
through the rebuilt module and natively (`rust/tda-core/tests/ellipsoid_fixtures.rs`).

## Mutants

21 mutants applied by hand to `rust/tda-core/src/ellipsoid/cech.rs` (the
version on the shared nerve), each run against three layers: the unit tests
(`cargo test -p tda-core --lib ellipsoid::cech`), the native replay of the API
oracle (`rust/tda-core/tests/ellipsoid_fixtures.rs`, the same 67 cases as the
API test, so the wasm rebuild per mutant was not run) and a short
differential (`differential check 20000 1000`). Runner and list:
`scratchpad/port-ellipsoid/cech/mut/` of the session (not committed).

| Mutant | Unit | Fixtures | Differential |
|---|---|---|---|
| M1 projection snap `1 - 1e-12` to `1 - 1e-10` | survived | survived | caught |
| M2 progress on `h` only (merit clause dropped) | survived | caught | caught |
| M3 purge rule `lambda <= 0` to `lambda < 0` | survived | caught | caught |
| M4 first ridge `1e-12` to `1e-10` | survived | caught | caught |
| M5 ridge growth ×100 to ×10 | survived | survived | survived |
| M6 Newton backtracking 60 to 30 halvings | survived | survived | caught |
| M7 inheritance test `<=` to `<` | survived | survived | caught |
| M8 inherited value `2 * (0.5 * v)` to `v` | survived | survived | survived |
| M9 an edge's (empty) witness may be inherited | survived → **caught** | survived | survived |
| M10 inherit from every facet, not the parent | survived | caught | caught |
| M11 closure checked before the value | survived | survived | survived |
| M12 cutoff `value <= c` instead of `!(value > c)` | survived | survived | survived |
| M13 subset reduction keeps the last best on ties | survived | survived | caught |
| M14 normalisation `!(q > 0)` to `q < 0` | survived | survived | caught |
| M15 halving `x / 2` to `x * 0.5` | survived | survived | survived |
| M16 Frank–Wolfe stop `>` to `>=` | survived | survived | survived |
| M17 stopping test `<=` to `<` | survived | survived | survived |
| M18 coincident centres not detected | caught | survived | caught |
| M19 witness re-test of the lifted certificate skipped | survived | survived | caught |
| M20 Newton slope over the first k entries only | survived | caught | caught |
| M21 Frank–Wolfe 60 to 59 halvings | survived | survived | survived |

14 of 21 are caught by at least one layer (M9 after the unit test
`a_candidate_is_never_inherited_from_an_edge` was added for it: the
generator never puts a later point exactly at the origin, where an edge's
zero witness and zero upper radius would "cover" a candidate). The 7
survivors:

- **Equivalent.** M15: `x / 2` and `x * 0.5` are the same correctly rounded
  value in IEEE 754. M11: the closure check never fails (a kept coface has
  all its facets, as the header argues), so checking it before or after the
  value changes only a counter. M12: the two cutoffs differ only for a NaN
  value, and values are square roots of clamped non-negative numbers.
- **Not equivalent, out of the corpus's reach.** M8 differs only when
  `0.5 * v` loses a bit, below 2^-1021 (radii under about 4e-308). M17 differs
  only when `hi - lo` equals `tolerance * hi` exactly. M16 differs only when
  the worst `q` equals `h` exactly, where a Frank–Wolfe step cannot make
  progress anyway. M5 and M21 change the ridge after a failed first ridge and
  the 60th halving, paths the corpus does not reach.

## The engine oracle without the C++

`differential record` writes `test/fixtures/ellipsoid_rust/cech_engine.txt`
from the C++ alone, and `rust/tda-core/tests/ellipsoid_cech_engine.rs`
replays it with no C++: 404 MIR families (families 0 to 399 of the
differential, its 17-member family, and three solver refusals), every
certificate field bit for bit; 183 complexes in the header's emission order
before halving (count, FNV-1a hash of every vertex and value bit, full lists
up to 400 simplices, 122 of them; the first 150 clouds of the differential
under 20,000 simplices,
8 clouds on which mutants first differed (two heavier ones, 0.6 and
4 million simplices, left out to keep the test to seconds), and 25 raw engine calls the
module never makes: budgets after the vertices, the edges and among the
triangles, MIR tolerances and iteration caps, tangent dimensions, floors,
solver settings), and 22 refusals with the C++ texts, among them every text
reachable only by a raw call (the budget, the MIR and option checks).

Against that test alone the 21 mutants above give: caught M1, M2, M3, M4,
M6, M7, M10, M13, M14, M18, M19, M20 (all six that only the differential
caught: M1, M6, M7, M13, M14, M19); survived M5, M8, M9 (caught by the unit
test), M11, M12, M15 (`x / 2` is in the entry point, which this test does not
call; equivalent anyway), M16, M17, M21.

## Speed

**Not published.** The rule (CONTEXT rule 6) is three consecutive one-minute
load averages below 6; between 23:33 on 2026-10-15 and 03:37 on 2026-10-16
they ranged from 4.8 to 39 and were never below 6 three times in a row while
the timing ran (03:20–03:23: 5.27, 4.82, 6.26). `archive/cpp:benchmarks/rust_ellipsoid_cech/run.sh 0 0 11` reproduces
the table (three complexes of 2,700 to 5,400 simplices, and 20,000 solves of
3 and 4 members) on a quiet machine.

What the loaded runs were used for: a profile showed about 15% of the
Rust MIR solve in zeroing the 16 × 16 Newton buffers, which the C++ leaves
uninitialised; the commit "Keep the MIR Newton buffers across solves" removes
it, with the differential re-run before and after. No speed claim is made
here.
