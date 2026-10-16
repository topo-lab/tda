# Rust wing builder: agreement, mutants, speed

> Since 2026-10-16 the C++ harness of this record (`archive/cpp:benchmarks/rust_wing/differential.cpp`, `archive/cpp:benchmarks/rust_wing/run.sh`) and the C++
> it compared with (test/native, archive/cpp:rust/tda-core-c) are on the branch
> `archive/cpp` (tag `archive/cpp-2026-10-16`): `git show
> archive/cpp:benchmarks/rust_wing/<file>`. Main keeps its recorded outputs:
> `test/fixtures/wing_rust/differential.txt` (`rust/tda-core/tests/wing_differential.rs`). The record below is as of its date.

Measured on 2026-10-15 and 2026-10-16 for the port of
`archive/cpp:test/native/wing_complex.hpp` and the wing
glue of historical `src/persistent_cohomology.cpp` to `rust/tda-core/src/wing` (Apple M2
Ultra, macOS, Rust 1.98.1, Apple clang, the archived harness built by
`archive/cpp:benchmarks/rust_wing/run.sh`).

## Agreement (`build/differential check 200000 <seed>`, seeds 1 to 5)

Each input is a call of the wing complex's builder and of the wings'
geometry, on the C++ (the header plus the module glue of 0bd86e33, its edges
through the Rust core's flag builder as in the module, `sin` and `cos`
redirected to the libm crate's) and on the Rust C ABI (`tda_wing_complex`,
`tda_wing_geometry`). "Identical" means every double as a bit pattern, every
vertex id and offset, every order, every refusal's class and message.

| Seeds | Inputs | Simplices | Wings (geometry records) | Refusals (calls) | Cutoffs exactly at a birth | Differences |
|---|---:|---:|---:|---:|---:|---:|
| 1 to 5 | 1,000,000 | 342,647,379 | 12,026,744 | 369,632 | 74,808 | 0 |

Inputs, about 100,000 per category: uniform clouds at scales 1e-3 to 1e3,
noisy circles (noise 0 or 1e-6 to 1e-1), integer grid points (tied
neighbour distances, repeated points), duplicates, collinear points (axis
and diagonal), near-collinear points (jitter 1e-16 to 1e-4), 1e-150 and
1e150 scales, clouds translated by 1e6, and pairs of points 1e-16 to 1e-8
apart (the 1e-14 coincidence threshold); 2 to 21 points, one in eight up to
60. Normals: k from 2 to 9 (half the inputs), or supplied (random lengths
0.6 to 1.9, radial, axis aligned); now and then a refused k (2.5, 1), a zero,
NaN or overlong normal, a normals array of the wrong length. q and theta on
the API's grids ({0, 0.2, 1/3, 0.5, 1}, {pi/2, pi/3, pi/4, 0.3}) or at
random, now and then out of range; simplex caps 0 to 3 (3 only up to 16
points); maxEps infinite, 1e-2 to 10 (scaled with the 1e-150 and 1e150
clouds), exactly one of the C++'s births (a tenth of the inputs; the cutoff
is inclusive), or 0 or NaN; now and then an odd coordinate count, one point
or an infinite coordinate.

The same run after the optimisation of 2026-10-16 (each vertex's
renormalised normal and unit wing computed once instead of once per pair,
which the C++ does): 1,000,000 inputs, 0 differences, the counts above
unchanged.

With the header's `sin` and `cos` left to Apple's libm instead, the same
check finds 51 differences in the first 2,000 inputs: the harness sees a
last-bit change in the wings.

The API oracle (`test/wing_oracle.test.mjs`, recorded from the C++ builder
through the public API before the port: 183 cases, 10 engine and 7
TypeScript refusals) passes unchanged, and `rust/tda-core/tests/wing_fixtures.rs`
reproduces its 176 engine cases natively (984 wings, 54,136 simplices, 10
refusals).

## Mutants

22 mutants applied by hand to `rust/tda-core/src/wing/mod.rs`
(`mutate.py`, kept with the run logs outside the repository), each run
against four layers: the unit tests (`cargo test -p tda-core --lib wing`
and `-p tda-core-c wing`), the Rust fixture test (`wing_fixtures.rs`), this
differential (`check 20000 1`) and the API oracle (`test/wing_oracle.test.mjs`
on a module rebuilt with the mutant). The number in the differential column
is the count of differing calls out of 40,000.

| Mutant | Unit | Fixtures | Differential | API |
|---|---|---|---|---|
| M1 tied neighbours by highest index | caught | caught | caught (2,246) | caught |
| M2 circle-fit sums in reverse order | survived | caught | caught (6,589) | caught |
| M3 curvature clamp 1e6 to 1e5 | survived | survived | caught (261) | survived |
| M4 rotation the other way (u and u' swapped) | survived | caught | caught (17,133) | caught |
| M5 platform `sin` instead of the libm crate's | caught | survived | caught (341) | survived |
| M6 vertex-edge det guard 1e-14 to 1e-12 | survived | survived | caught (27) | survived |
| M7 sigma tolerance without max(1, \|eps\|) | survived | caught | caught (103) | caught |
| M8 parallelogram slop 1e-4 to 1e-9 | survived | survived | caught (37) | survived |
| M9 q = 0 birth min(t, s) instead of max | survived | caught | caught (1,031) | caught |
| M10 no second normalisation in pair_birth | survived | caught | caught (1,994) | caught |
| M11 flag expansion capped at 2 | survived | caught | caught (1,761) | caught |
| M12 max_eps check accepts 0 and NaN | caught | survived | caught (1,982) | survived |
| M13 cutoff strict (`<` for `<=`) | caught (after round 2) | survived | caught (1,093, after round 2) | survived |
| M14 coincidence threshold 1e-14 to 1e-10 | caught (after round 2) | survived | caught (1,105, after round 2) | survived |
| M15 q = 0 parallel-ray guard 1e-14 to 1e-8 | survived | survived | caught (22) | survived |
| M16 PCA normal toward the centroid | survived | caught | caught (1,816) | caught |
| M17 neighbourhood scale without the 1e-18 | survived | caught | caught (1,974) | caught |
| M18 circle-fit singularity guard 1e-18 to 1e-12 | survived | caught | caught (722) | caught |
| M19 outline order C', B' swapped | survived | caught | caught (14,844) | caught |
| M20 spine D as q * (-alpha) instead of (-q) * alpha | survived | survived | survived | survived |
| M21 unit-normal check \|n\|^2 < 9 instead of < 4 | survived | caught | survived | caught |
| M22 sigma tolerance with `f64::max` instead of C++ `std::max` | survived | survived | survived | survived |

20 of 22 are caught by at least one layer, the differential alone catching
19. Round 1 left M13 and M14 alive in every layer; round 2 added two unit
tests (`an_edge_born_exactly_at_the_cutoff_is_kept`,
`only_points_within_1e_14_count_as_coincident`) and two input groups to the
differential (cutoffs exactly at a birth, pairs 1e-16 to 1e-8 apart), which
catch both. The 2 survivors are equivalent:

- M20: `(-q) * a` and `q * (-a)` are the same double for every `q` and `a`
  (negation is exact and rounding is symmetric about zero).
- M22: `f64::max(1, x)` and `std::max(1, x)` differ only when `x` is NaN; a
  NaN `eps` fails `eps > 1e-15` first, so the tolerance is never read.

M21 escapes the differential because its refused normals have |n|^2 of 0,
NaN or 9 (exactly at the mutant's bound); the oracle's normal of length 2
catches it. M3, M5, M6, M8 and M15 move results only in inputs the
differential draws in bulk; the recorded fixtures are too few to see them.

## Recorded differential cases (replayed without the C++)

The differential needs the C++, which leaves `main` when the migration ends.
To keep what it pins, `build/differential record 20000 1 <file>` writes
seeded cases with the C++'s outputs: 32 cases by hand (refusals the
TypeScript checks keep from the module: odd and empty coordinate arrays,
non-finite coordinates, normals of the wrong length, k of 1, 2.5, NaN,
infinite, 1e10 and 2^31 - 1, zero, short, long and NaN normals, q and theta
out of range or NaN, a negative cap, cutoffs of 0, -1 and NaN) and 20,000
seeded ones, each as its inputs (IEEE bits) and, for the complex and the
geometry, the refusal or the count and an FNV-1a hash of the output bits.
`rust/tda-core/tests/wing_differential.rs` replays such a file through the
Rust builder; on the whole 20,032-case recording it agrees on every case.

`test/fixtures/wing_rust/differential.txt` keeps 608 of them, unedited: the
32 by hand, up to 25 (evenly spread) of the cases each mutant of the table
above changes, and 150 at random. Rerun against `cargo test -p tda-core`
alone (no C++), the mutants the committed tests did not catch before now
fail it:

| Mutant | Recorded cases it changes (of 20,032) | `cargo test -p tda-core` |
|---|---:|---|
| M3 curvature clamp 1e6 to 1e5 | 161 | fails (`wing_differential`) |
| M6 vertex-edge det guard 1e-14 to 1e-12 | 295 | fails (`wing_differential`) |
| M8 parallelogram slop 1e-4 to 1e-9 | 108 | fails (`wing_differential`) |
| M15 q = 0 parallel-ray guard 1e-14 to 1e-8 | 95 | fails (`wing_differential`) |
| M10 no second normalisation (now in `pair_vertex`) | n/a (reworded) | fails (`wing_differential`) |
| M21 unit-normal check \|n\|^2 < 9 | 1 (`normal_long`) | kept in the file |

M5, M13 and M14 fail the unit tests first. M20 and M22 change no recorded
case (they are equivalent, above).

## Speed

**Not measured.** The `time` mode (`archive/cpp:benchmarks/rust_wing/run.sh 0 11`: a noisy two-lobed curve of
200 to 1,000 points with estimated and radial normals, q of 0, 0.3 and 0.5,
caps 1 and 2; C++ and Rust in alternating rounds on the same input, outputs
checked identical first) needs a quiet machine: three consecutive one-minute
load averages below 6. The one-minute load average was 24 to 52 from 23:33
on 2026-10-15 and 13 to 23 around 00:25 on 2026-10-16, so no timing is
published.
