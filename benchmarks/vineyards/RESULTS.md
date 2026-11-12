# Vineyards: measurements

Native builds, single-threaded, same inputs and same task for every
implementation; [README.md](README.md) states the task, the inputs, the
implementations and how to run this again. `results.json` has every summary
of this run.

**Provisional.** The rule for timing on this machine is a 1-minute load
average below 18 (at least 6 of the 24 cores idle). It was never met during
this run: other jobs kept the load between 30 and 49, and all 1,426 runs
started above the limit. The implementations were interleaved (one run each
per round, the order rotated), so they shared that load, but the absolute
times are slower and noisier than on a quiet machine, and the ratios should
be measured again when the rule can be met (`run.py` without
`--provisional` waits for it).

Machine: Apple M2 Ultra, 24 cores, Darwin 25.6.0 arm64. Date: 2026-11-13. Commit a9c35eea, rustc 1.98.1 (48a229cea 2026-09-01).
Load average (1 min) when the runs started: min 30.4, median 42.3, max 48.7; 1426 of 1426 runs started above 18.
Rounds: 5; medians, with [min, max].

Every implementation's final pairing was equal to ours on every input it was
run on (25 implementations on the tiny inputs, 23 on the small, 22 on the
medium; SHA-256 of the pairing file) before it was timed.

## Transpositions (update)


| input | cells | transpositions | ours | fastest other | ours against it | next others |
|---|---:|---:|---:|---|---|---|
| rips-tiny | 342 | 3870 | 7.0 ns each [3.5 ns each, 7.1 ns each] | gudhi chain intrusive list: 14.9 ns each (1×) | 2.1× faster | gudhi chain naive vector 1.0×, gudhi chain heap 1.1×, gudhi chain set 1.1× |
| random-tiny | 484 | 4000 | 18.0 ns each [10.1 ns each, 18.1 ns each] | gudhi chain unordered set: 32.4 ns each (1×) | 1.8× faster | gudhi chain intrusive list 1.9×, dionysus2 u 2.4×, gudhi chain small vector 2.5× |
| rips-small | 2451 | 240339 | 6.0 ns each [2.8 ns each, 6.2 ns each] | gudhi chain unordered set: 9.0 ns each (1×) | 1.5× faster | dionysus2 u 1.1×, dionysus2 v 1.1×, gudhi chain vector 1.4× |
| grid-small | 9283 | 1835877 | 2.6 ns each [2.5 ns each, 5.7 ns each] | gudhi chain unordered set: 9.0 ns each (1×) | 3.5× faster | dionysus2 v 1.1×, dionysus2 u 1.1×, gudhi chain small vector 1.3× |
| random-small | 2943 | 200000 | 12.0 ns each [5.5 ns each, 12.8 ns each] | gudhi chain unordered set: 23.8 ns each (1×) | 2.0× faster | gudhi chain small vector 1.7×, gudhi chain vector 1.7×, gudhi chain naive vector 1.7× |
| strict-small | 2545 | 46695 | 4.0 ns each [3.8 ns each, 9.1 ns each] | gudhi chain unordered set: 14.9 ns each (1×) | 3.7× faster | dionysus2 u 1.4×, dionysus1 1.7×, dionysus2 v 1.8× |
| rips-medium | 52644 | 20439715 | 2.5 ns each [2.5 ns each, 3.2 ns each] | dionysus2 u: 7.5 ns each (1×) | 3.0× faster | gudhi chain unordered set 1.1×, dionysus2 v 1.2×, dionysus1 1.4× |
| grid-medium | 85443 | 12826036 | 2.9 ns each [2.5 ns each, 3.9 ns each] | dionysus2 v: 13.0 ns each (1×) | 4.4× faster | dionysus1 1.0×, dionysus2 u 1.0×, gudhi chain unordered set 1.1× |
| random-medium | 43410 | 2000000 | 7.2 ns each [6.3 ns each, 11.4 ns each] | gudhi chain unordered set: 40.5 ns each (1×) | 5.6× faster | dionysus2 u 1.4×, dionysus2 v 1.4×, dionysus1 1.6× |
| strict-medium | 40922 | 2497025 | 4.1 ns each [3.9 ns each, 4.1 ns each] | dionysus2 u: 19.8 ns each (1×) | 4.8× faster | dionysus1 1.4×, gudhi ru naive vector 1.8×, gudhi ru intrusive set 2.0× |

Geometric mean against the fastest other implementation of each row: 3.0× faster.

"gudhi" is GUDHI's `Persistence_matrix` in the named configuration (RU matrix
or chain matrix, and the column type); all 18 are run and the fastest of
the row is the one compared. The other implementations on the same inputs,
median nanoseconds per transposition: Dionysus 2 (`VineyardU`) 7.5 to 79,
Dionysus 2 (`VineyardV`) 9.2 to 140, Dionysus 1 10.8 to 152, Oineus 1,211
to 3,222 (tiny and small inputs), BATS 5,222 and 9,147 (tiny inputs, one
warm-started update per transposition), pbsig 0.9 and 1.4 milliseconds
(tiny inputs, Python).

## Initial decomposition

| input | cells | transpositions | ours | fastest other | ours against it | next others |
|---|---:|---:|---:|---|---|---|
| rips-tiny | 342 | 3870 | 0.08 ms [0.05 ms, 0.08 ms] | gudhi ru small vector: 0.07 ms (1×) | 1.1× slower | gudhi ru intrusive list 1.2×, gudhi ru vector 1.6×, gudhi ru unordered set 1.8× |
| random-tiny | 484 | 4000 | 0.12 ms [0.08 ms, 0.13 ms] | gudhi ru intrusive list: 0.17 ms (1×) | 1.4× faster | gudhi ru vector 1.3×, dionysus2 u 1.3×, bats 1.5× |
| rips-small | 2451 | 240339 | 0.63 ms [0.41 ms, 0.64 ms] | gudhi ru intrusive list: 1.01 ms (1×) | 1.6× faster | gudhi ru list 1.3×, gudhi ru small vector 1.8×, gudhi ru heap 2.4× |
| grid-small | 9283 | 1835877 | 0.97 ms [0.95 ms, 1.71 ms] | gudhi ru intrusive list: 1.01 ms (1×) | 1.0× faster | gudhi ru small vector 1.5×, gudhi ru list 2.0×, gudhi ru intrusive set 2.1× |
| random-small | 2943 | 200000 | 0.80 ms [0.51 ms, 0.81 ms] | gudhi ru intrusive list: 0.71 ms (1×) | 1.1× slower | gudhi ru list 2.3×, gudhi ru vector 2.3×, gudhi ru small vector 3.3× |
| strict-small | 2545 | 46695 | 0.85 ms [0.81 ms, 1.27 ms] | gudhi ru intrusive list: 1.98 ms (1×) | 2.3× faster | gudhi ru naive vector 1.6×, dionysus2 u 1.9×, gudhi ru intrusive set 2.3× |
| rips-medium | 52644 | 20439715 | 18.78 ms [18.64 ms, 19.70 ms] | gudhi ru intrusive list: 35.13 ms (1×) | 1.9× faster | gudhi ru naive vector 1.6×, gudhi ru small vector 1.7×, gudhi ru list 1.7× |
| grid-medium | 85443 | 12826036 | 10.22 ms [9.96 ms, 10.42 ms] | gudhi ru intrusive list: 10.59 ms (1×) | 1.0× faster | gudhi ru small vector 1.7×, gudhi ru list 1.9×, gudhi ru naive vector 1.9× |
| random-medium | 43410 | 2000000 | 13.24 ms [13.13 ms, 18.10 ms] | gudhi ru intrusive list: 20.63 ms (1×) | 1.6× faster | gudhi ru small vector 1.6×, gudhi ru naive vector 1.7×, gudhi ru vector 1.9× |
| strict-medium | 40922 | 2497025 | 45.25 ms [44.24 ms, 54.55 ms] | gudhi ru intrusive list: 125.72 ms (1×) | 2.8× faster | gudhi ru small vector 1.5×, gudhi ru vector 1.6×, gudhi ru naive vector 1.6× |

Geometric mean against the fastest other implementation of each row: 1.4× faster.

**Where we are not the fastest.** On two of the ten inputs (`rips-tiny`,
`random-small`) GUDHI's RU matrix builds its decomposition 1.1× faster than
ours, and on the two grids the two are level (1.0×). Our smallest samples on
those rows are below GUDHI's medians (0.05 ms and 0.51 ms), so a quiet
machine may or may not confirm the order; as measured, we are not the
fastest there. The reduction cannot use clearing in this form (the columns
that become zero are reduced to the end: the columns added to them are their
entries of U), and its working column is a general bit set; a working
column specialised for short columns, or a way to obtain the entries of U
of the cleared columns without reducing them, would be the place to look.
The initial decomposition is paid once per vineyard.

## The whole homotopy (decomposition, kinetic sort, vines)

| input | cells | our transpositions | ours | fastest other | its transpositions | ours against it |
|---|---:|---:|---:|---|---:|---|
| strict-small | 2545 | 46695 | 8.0 ms [4.5 ms, 8.1 ms] | dionysus2 homotopy u: 41.9 ms (1×) | 62565 | 5.2× faster |
| strict-medium | 40922 | 2497025 | 259.5 ms [248.0 ms, 393.5 ms] | dionysus2 homotopy u: 2985.0 ms (1×) | 3328957 | 11.5× faster |

Dionysus 2's own driver (`run_vineyard_linear_homotopy`) is the only other
homotopy driver found. Its timed call also converts its filtration object to
boundary columns, which ours has no equivalent of, and it makes more
transpositions than there are pairs to exchange (some pairs are exchanged
three times at one crossing time); both drivers return the vines as
segments, and its final pairing equals ours.

## Against recomputing from scratch with this package's reducer

| input | cells | one transposition (ours) | one recomputation | transpositions one recomputation pays for | the input's transpositions |
|---|---:|---:|---:|---:|---:|
| rips-tiny | 342 | 7.0 ns | 27 µs | 3858 | 3870 |
| random-tiny | 484 | 18.0 ns | 38 µs | 2092 | 4000 |
| rips-small | 2451 | 6.0 ns | 166 µs | 27447 | 240339 |
| grid-small | 9283 | 2.6 ns | 232 µs | 89681 | 1835877 |
| random-small | 2943 | 12.0 ns | 202 µs | 16818 | 200000 |
| strict-small | 2545 | 4.0 ns | 147 µs | 36870 | 46695 |
| rips-medium | 52644 | 2.5 ns | 1654 µs | 655975 | 20439715 |
| grid-medium | 85443 | 2.9 ns | 2291 µs | 779240 | 12826036 |
| random-medium | 43410 | 7.2 ns | 1425 µs | 198542 | 2000000 |
| strict-medium | 40922 | 4.1 ns | 4050 µs | 987981 | 2497025 |

"One recomputation" is `persistence_diagram_auto` of this package (the
reducer behind `persistence`, with clearing, the cheaper of homology and
cohomology) on the complex in the order reached, the median over five
points of the schedule; its pairing was equal to the maintained one at each
of them.

**Where the vineyard loses.** A transposition costs a few nanoseconds and a
recomputation a few hundred microseconds to a few milliseconds, so the
update is ahead only while the transpositions between two diagrams one
needs are fewer than the third column: about 2,000 to 4,000 on the tiny
inputs, 17,000 to 90,000 on the small, 200,000 to 1,000,000 on the medium.
Every homotopy input here has at least that many transpositions end to end
(`rips-tiny`: 3,870 against 3,858, level; `rips-medium`: 20.4 million
against 0.66 million): to get only the diagram at the end of such a
homotopy, recomputing it is as fast or faster, here by up to 31×. The update is the faster way when the diagram is needed at every
transposition or at more intermediate times than that ratio, and it is the
only one of the two that follows each class through time, which is what a
vineyard is.

## Not run

- bats: rips-small, grid-small, random-small, strict-small, rips-medium, grid-medium, random-medium, strict-medium
- oineus: rips-medium, grid-medium, random-medium, strict-medium
- pbsig: rips-small, grid-small, random-small, strict-small, rips-medium, grid-medium, random-medium, strict-medium

BATS and pbsig are run on the tiny inputs only, and Oineus on the tiny and
small ones: at their cost per transposition the larger schedules take from
minutes to days. The implementations that were found and could not be run
at all are listed in README.md.
