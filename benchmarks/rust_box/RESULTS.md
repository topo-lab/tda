# Rust box filtration: agreement, mutants, speed

> Since 2026-10-16 the C++ harness of this record (`archive/cpp:benchmarks/rust_box/differential.cpp`, `archive/cpp:benchmarks/rust_box/run.sh`) and the C++
> it compared with (test/native, archive/cpp:rust/tda-core-c) are on the branch
> `archive/cpp` (tag `archive/cpp-2026-10-16`): `git show
> archive/cpp:benchmarks/rust_box/<file>`. Main keeps its recorded outputs:
> `test/fixtures/box_rust/engine.txt` (600 seeded clouds and the edge cases, `rust/tda-core/tests/box_engine_fixtures.rs`). The record below is as of its date.

Measured on 2026-10-15 for the port of `archive/cpp:test/native/box_filtration.hpp` to `rust/tda-core/src/boxes.rs` (Apple M2
Ultra, macOS, Rust 1.98.1, Apple clang, the archived harness built by
`archive/cpp:benchmarks/rust_box/run.sh`).

## Agreement (`archive/cpp:benchmarks/rust_box/run.sh 100000 0`)

The C++ side is the module's old path (the header's builder for the edges,
the core's flag builder for the complex, as `buildBox` did), the Rust side
`tda_box_filtration`. "Identical" means every box of every step, every count
and diagnostic, the complex in its documented order (dimensions, values,
offsets, vertices) and every refusal's kind and text, each double as a bit
pattern.

| Run | Cases | Identical | Simplices | Box coordinates | With a step cap |
|---|---:|---:|---:|---:|---:|
| The port (`5763d39d`) | 100,000 random + 31 edge cases (22 refusals) | all | 1,254,548,076 | 40,208,660 | 29,983 |
| With the breakpoint selection (`54d416e6`) | 100,000 random + 31 edge cases (22 refusals) | all | 1,254,548,076 | 40,208,660 | 29,983 |

The random cases cycle through ten categories, 10,000 each: uniform 2D and
3D at scales 1e-3 to 1e3, integer grids (tied breakpoints and distances),
duplicates, collinear clouds (on an axis or a random line), clouds 1e6 to
1e12 from the origin, 1e-200 and 1e150 scales, clusters with outliers, and 0
to 3 points. The edge cases are every check of the builder (dimension, step,
growth, simplex cap, coordinate count, non-finite coordinates), the step
count past the int range with and without a cap, m = 2^31 - 1 and 2^31, and
buffers past 2^28 - 1 doubles.

The API oracle (`test/box_oracle.test.mjs`, recorded from the C++ through the
public API before the port) adds 78 cases, 8 of them refusals; it passes
unchanged, and `rust/tda-core/tests/box_fixtures.rs` replays the same file
natively.

**A finding about the C++, not the port:** 2,329 of the 10,000 cases at
1e-200 and 1e150 scales hit the growth solver's iteration cap
(`diagnostics.iterationCapHits` > 0, documented as "must be 0") in both
implementations alike; no other category does. The solver's guards are
relative to `1 + |x|` (`box_descent_tolerance`, the breakpoint snap, the face
snaps), so they are absolute at scales far from 1. The port keeps that
behaviour; a scale-free guard is a separate change.

## Mutants

24 mutants applied by hand to `rust/tda-core/src/boxes.rs` at the port commit
(before the optimisation commit), each run against three layers: the unit
tests (`cargo test` of the module and of its C ABI), the Rust fixture test
(the API oracle's file replayed natively) and a short differential
(`differential check 3000`, against the C++). The API layer itself (a
WebAssembly build per mutant) was not run; the fixture layer reads the same
recorded file.

| Mutant | Unit | Fixtures | Differential | Survivor |
|---|---|---|---|---|
| Breakpoint snap 1e-12 to 1e-11 | survived | survived | caught |  |
| Growing breakpoint kept at the snap (> to >=) | survived | survived | survived | not equivalent: needs a breakpoint equal to its snap to the bit |
| Slope guard strict (> to >=) | survived | survived | survived | not equivalent in principle: needs growth tuned so that the two products differ by exactly the guard |
| Slope guard without its slack | survived | caught | caught |  |
| Last segment end (>= to >) | survived | survived | survived | equivalent: at right = max_step the walk sets step = max_step either way and every later breakpoint is >= it |
| Shrinking before growing | survived | survived | survived | equivalent: F is convex along each line, so the +S and -S moves cannot both lower the cost; no tie between them is ever taken |
| Descent ties to the last mask (< to <=) | survived | caught | caught |  |
| Widening ties to the last mask (> to >=) | survived | survived | caught |  |
| Face snap relative to cap only | survived | survived | survived | not equivalent: needs cap - moved within 1e-12 of the snap's two forms; not reached |
| Zero snap off | survived | survived | caught |  |
| Descent tolerance zero | survived | caught | caught |  |
| Iteration cap 256 to 16 | survived | survived | caught |  |
| Closed neighbourhood | survived | caught | caught |  |
| No face snap when the cap binds | survived | survived | survived | not equivalent in principle (lower - cap can differ from pivot - reach in the last bit); not reached |
| Step count by ceiling (no + 1) | caught | caught | caught |  |
| Edge birth on open overlap (<= to <) | caught | caught | caught |  |
| Coverage delta in reverse order | survived | caught | caught |  |
| Width term from the cost, not the step | survived | survived | caught |  |
| Edges kept only from dimension 2 | survived | caught | caught |  |
| Cap compared with >= | survived | survived | survived | equivalent: at m = maxSteps both return maxSteps |
| Size limit off by one (> to >=) | survived | survived | survived | not equivalent at exactly (steps + 1) = (2^28 - 1) / (2 n d) steps, which takes a 2 GiB buffer to test |
| Excess below counted when zero (> to >=) | survived | survived | survived | equivalent: below = 0 gives 0 either way |
| std::max in the coverage delta replaced by f64::max | survived | survived | survived | equivalent: no NaN reaches it; a -0/+0 choice does not change a comparison |
| Breakpoints sorted descending | survived | caught | caught |  |

14 of 24 are caught by at least one layer. Of the 10 survivors, 5 are
equivalent (argued in the table) and 5 change the result only on inputs that
hit a comparison exactly at its threshold, which none of the 100,000 random
and degenerate cases did.


## The committed engine fixture (2026-10-16)

Review 17 (B2, B3) found that the thresholds and the engine's own refusal
texts were pinned only by this differential, which needs the C++ and leaves
main with it; the reviewer's mutants "iteration cap 256 to 16" and
"widening ties to the last subset" passed every committed test.
`differential record 60` wrote `test/fixtures/box_rust/engine.txt` from the
C++: 60 seeded cases from each of the ten categories (boxes kept, simplex
cap at most 1; 16 reach the iteration cap) and the 31 edge cases (22
refusals with kind and text), each result a 64-bit FNV-1a hash of every
output's bits and four counts. `rust/tda-core/tests/box_engine_fixtures.rs`
replays it without the C++.

The same 24 mutants against that test alone (the sort mutant is now "order
statistic one below the walk's end", the optimisation having removed the
sort). "Breakpoint snap 1e-12 to 1e-11" survived the 600 cases, so the two
cases of a 6,000-case differential run that tell it from the C++ (767 and
3,057, both at 1e-150 scale) were appended from the C++ with
`differential append ... snap 767 3057`; it then fails.

| Mutant | `box_engine_fixtures` |
|---|---|
| Breakpoint snap 1e-12 to 1e-11 | caught (after the 2 appended cases) |
| Growing breakpoint kept at the snap (> to >=) | survived |
| Slope guard strict (> to >=) | survived |
| Slope guard without its slack | caught |
| Last segment end (>= to >) | survived |
| Shrinking before growing | survived |
| Descent ties to the last mask (< to <=) | caught |
| Widening ties to the last mask (> to >=) | caught |
| Face snap relative to cap only | survived |
| Zero snap off | caught |
| Descent tolerance zero | caught |
| Iteration cap 256 to 16 | caught |
| Closed neighbourhood | caught |
| No face snap when the cap binds | survived |
| Step count by ceiling (no + 1) | caught |
| Edge birth on open overlap (<= to <) | caught |
| Coverage delta in reverse order | caught |
| Width term from the cost, not the step | caught |
| Edges kept only from dimension 2 | caught |
| Cap compared with >= | survived |
| Size limit off by one (> to >=) | survived |
| Excess below counted when zero (> to >=) | survived |
| std::max in the coverage delta replaced by f64::max | survived |
| Order statistic one below the walk's end | caught |

14 of 24 fail the committed test, including both of the reviewer's
mutants. The survivors are the 10 of the table above (5 equivalent, 5 at a
threshold no corpus reached); none was caught by the differential either.

## Speed

**Not measured.** The `time` mode of `archive/cpp:benchmarks/rust_box/differential.cpp` (C++ and Rust in
alternating rounds on the same inputs, outputs checked identical first) and
`wasm_ab.mjs` (the old and the new module through the API) need a quiet
machine: three consecutive one-minute load averages below 6. The one-minute
load average stayed between 20 and 48 from 22:56 on 2026-10-15 to 00:30 on
2026-10-16, so no timing is published. Runs made anyway under that load, as
a check for a slowdown and not as measurements, did not show the Rust slower
than the C++ on any input of either script.

The optimisation commit (`54d416e6`) replaces the sort of every line
search's breakpoints by one order statistic; it is guarded by the
100,000-case run above (identical) and the API fixtures.
