# Rust volume-optimal cycles: agreement, mutants, speed

> Since 2026-10-16 the C++ harness of this record (`archive/cpp:benchmarks/rust_voc/differential.cpp`, `archive/cpp:benchmarks/rust_voc/run.sh`; the script already failed
> to build at 9bbbef70, as it compiled the Geogram PSM removed on 2026-10-15) and the C++
> it compared with (test/native, archive/cpp:rust/tda-core-c) are on the branch
> `archive/cpp` (tag `archive/cpp-2026-10-16`): `git show
> archive/cpp:benchmarks/rust_voc/<file>`. Main keeps its recorded outputs:
> `test/fixtures/volume_optimal_rust/oracle.json` (`test/volume_optimal_oracle.test.mjs`) and `test/fixtures/witness_voc/`. The record below is as of its date.

Measured on 2026-10-15 for the port of `archive/cpp:test/native/volume_optimal_cycle.hpp`
to `rust/tda-core/src/voc` (Apple M2 Ultra, macOS, Rust 1.98.1, Apple clang,
the archived harness built by `archive/cpp:benchmarks/rust_voc/run.sh`).

## Agreement (`archive/cpp:benchmarks/rust_voc/run.sh 10000 0`)

Each complex is compared on every pair, at `minPersistence` equal to its
median persistence, and on single-pair queries (exact, 5e-10 inside the
tolerance, 2e-9 outside it, an absent pair). "Identical" means every double
as a bit pattern, every vertex id and offset, every order, every message.
The frozen reference is `archive/cpp:test/native/volume_optimal_reference.hpp`, the
engine before the 2026-10-05 rewrite (with the same stable result sort).

| Set | Complexes | Results | All pairs identical | minPersistence identical | Single pairs identical | Frozen reference identical |
|---|---|---|---|---|---|---|
| Random weighted alpha (3D and planar, 4 to 300 points, a fifth weighted, half shuffled, a quarter with reversed vertex lists) | 10,000 | 1,326,288 | 10,000 | 9,926 / 9,926 | 129,112 / 129,112 | 1,000 / 1,000 (every tenth) |
| Tie-heavy (1,000 alpha complexes with values rounded up to 1/8; 195 grid triangulations k = 2..40 with values on a 1/8 grid, 39 of them also shuffled) | 1,234 | 265,672 | 1,234 | 237 / 237 | 4,078 / 4,078 | 334 / 334 |
| Refusals (`archive/cpp:test/native/test_volume_optimal_fast.cpp`'s list), plus 3 single-pair argument refusals | 13 | — | 13 (same message) | — | 3 / 3 | 13 / 13 |

232 of the tie-heavy complexes hold equal (birth, death) pairs (the largest
run of equal pairs is 164 long). 0 differences of any kind. The run took
about 4 minutes on a loaded machine (one-minute load average 15 to 38).

The API oracle (`test/volume_optimal_oracle.test.mjs`, recorded from the C++
engine through the public API before the port) adds 270 complexes, 3,988
calls and 355,193 results, and 24 refusals; it passes unchanged.

## Mutants

23 mutants applied by hand to `rust/tda-core/src/voc/mod.rs`, each run
against three layers: the unit tests (`cargo test`, `rust/tda-core/src/voc/tests.rs`
and `archive/cpp:rust/tda-core-c/src/voc.rs`), this differential (`archive/cpp:benchmarks/rust_voc/run.sh 1000 0`) and the
API tests (`test/volume_optimal_oracle.test.mjs`, `test/volume_optimal.test.mjs`,
`test/witness_voc.test.mjs`, 371 tests).

| Mutant | Unit | Differential | API |
|---|---|---|---|
| Union direction reversed (`>` to `<`) | caught | caught | caught |
| Union direction `>` to `>=` | survived | survived | survived |
| Zero-persistence filter `>` to `>=` | survived | survived | caught |
| Boundary in reverse lexicographic order | caught | caught | caught |
| Volume breadth-first instead of depth-first | survived | caught | caught |
| A duplicate keeps its last copy | caught | survived | caught |
| Closure check off | caught | caught | caught |
| Closure check strict (`<=` to `<`) | caught | caught | caught |
| Tolerance `<=` to `<` | caught | survived | caught |
| Equal persistence takes the last match | caught | caught | caught |
| Results sorted by death first | caught | caught | caught |
| Result sort unstable (`sort_unstable_by`) | caught | caught | caught |
| Cycle vertices not deduplicated | caught | caught | caught |
| Three cofaces allowed | caught | caught | caught |
| minPersistence `>` to `>=` | caught | caught | caught |
| minPersistence ignored | caught | caught | caught |
| CSR offsets not checked for decrease | caught | survived | caught |
| -0 ordered below +0 | caught | survived | caught |
| `found` forced to 1 | survived | survived | survived |
| Hash salt dropped | survived | survived | survived |
| Empty-simplex and finiteness checks swapped | caught | caught | caught |
| Exterior node ranked lowest | caught | caught | caught |
| `death < birth` to `death <= birth` in the target check | survived | survived | caught |

20 of 23 are caught by at least one layer. The 3 survivors are equivalent:
positions in the filtration are distinct, so `>` and `>=` in the union
direction never differ; a merge-tree volume never has an empty boundary, so
`found` is always 1 for a found pair; the hash only decides the table
layout. The spike (report 04 §1.5) found the same equivalences.

## Speed

**Not measured.** The `time` mode (`archive/cpp:benchmarks/rust_voc/run.sh 0 11`: alpha complexes of 1,000 to
100,000 points, C++ and Rust in alternating rounds on the same input, outputs
checked identical first) needs a quiet machine: three consecutive one-minute
load averages below 6. The one-minute load average stayed between 7 and 45
from 11:40 to the time of the last check on 2026-10-15, so no timing is
published. The spike's profile (report 04 §1.6) showed the same cost
structure on both sides; no speed claim is made.
