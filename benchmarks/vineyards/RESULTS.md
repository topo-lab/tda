# Vineyards: measurements

Native builds, single-threaded, same inputs and same task for every
implementation; [README.md](README.md) states the task, the inputs, the
implementations and how to run this again. `results.json` has every summary
of this run.

Timed under the rule for this machine: a run starts only when the 1-minute
load average is below 18 (at least 6 of the 24 cores idle).

Machine: Apple M2 Ultra, 24 cores, Darwin 25.6.0 arm64. Date: 2026-11-15. Commit 3a714584, rustc 1.98.1 (48a229cea 2026-09-01).
Load average (1 min) when the runs started: min 4.7, median 7.3, max 9.5; 0 of 1898 runs started above 18.
Rounds: 7; medians, with [min, max].

Every implementation's final pairing was equal to ours on every input it was
run on (25 implementations on the tiny inputs, 23 on the small, 22 on the
medium; SHA-256 of the pairing file) before it was timed.

## Transpositions (update)


| input | cells | transpositions | ours | fastest other | ours against it | next others |
|---|---:|---:|---:|---|---|---|
| rips-tiny | 342 | 3870 | 3.2 ns each [3.1 ns each, 3.4 ns each] | gudhi chain unordered set: 10.4 ns each (1×) | 3.2× faster | gudhi chain naive vector 1.3×, gudhi chain intrusive list 1.3×, gudhi chain intrusive set 1.4× |
| random-tiny | 484 | 4000 | 9.3 ns each [9.1 ns each, 10.6 ns each] | gudhi chain intrusive list: 31.0 ns each (1×) | 3.3× faster | gudhi chain unordered set 1.0×, gudhi chain small vector 1.4×, gudhi ru intrusive list 1.5× |
| rips-small | 2451 | 240339 | 2.8 ns each [2.7 ns each, 3.2 ns each] | gudhi chain unordered set: 8.8 ns each (1×) | 3.1× faster | dionysus2 u 1.0×, dionysus2 v 1.1×, gudhi chain intrusive set 1.3× |
| grid-small | 9283 | 1835877 | 2.5 ns each [2.4 ns each, 2.7 ns each] | gudhi chain unordered set: 9.1 ns each (1×) | 3.6× faster | dionysus2 v 1.1×, dionysus2 u 1.1×, dionysus1 1.3× |
| random-small | 2943 | 200000 | 5.5 ns each [5.5 ns each, 6.0 ns each] | gudhi chain unordered set: 25.1 ns each (1×) | 4.5× faster | gudhi chain small vector 1.6×, gudhi chain vector 1.7×, gudhi chain naive vector 1.7× |
| strict-small | 2545 | 46695 | 3.8 ns each [3.8 ns each, 4.6 ns each] | gudhi chain unordered set: 15.2 ns each (1×) | 3.9× faster | dionysus2 u 1.3×, dionysus1 1.6×, dionysus2 v 1.7× |
| rips-medium | 52644 | 20439715 | 2.6 ns each [2.4 ns each, 3.0 ns each] | dionysus2 u: 7.4 ns each (1×) | 2.8× faster | gudhi chain unordered set 1.1×, dionysus2 v 1.2×, dionysus1 1.4× |
| grid-medium | 85443 | 12826036 | 2.7 ns each [2.6 ns each, 3.0 ns each] | dionysus2 u: 10.4 ns each (1×) | 3.9× faster | dionysus2 v 1.0×, gudhi chain unordered set 1.1×, dionysus1 1.3× |
| random-medium | 43410 | 2000000 | 6.9 ns each [6.4 ns each, 7.4 ns each] | gudhi chain unordered set: 47.7 ns each (1×) | 6.9× faster | dionysus2 v 1.2×, dionysus2 u 1.2×, dionysus1 1.4× |
| strict-medium | 40922 | 2497025 | 4.0 ns each [3.9 ns each, 4.4 ns each] | dionysus2 u: 18.1 ns each (1×) | 4.5× faster | gudhi chain unordered set 1.4×, dionysus1 1.6×, dionysus2 v 1.9× |

Geometric mean against the fastest other implementation of each row: 3.9× faster.

"gudhi" is GUDHI's `Persistence_matrix` in the named configuration (RU matrix
or chain matrix, and the column type); all 18 are run and the fastest of
the row is the one compared. The other implementations on the same inputs,
median nanoseconds per transposition: Dionysus 2 (`VineyardU`) 7.4 to 77,
Dionysus 2 (`VineyardV`) 9.0 to 69, Dionysus 1 10.7 to 72, Oineus 687
to 3,123 (tiny and small inputs), BATS 4,614 and 7,099 (tiny inputs, one
warm-started update per transposition), pbsig 0.6 and 0.9 milliseconds
(tiny inputs, Python).

## Initial decomposition

| input | cells | transpositions | ours | fastest other | ours against it | next others |
|---|---:|---:|---:|---|---|---|
| rips-tiny | 342 | 3870 | 0.05 ms [0.04 ms, 0.05 ms] | gudhi ru intrusive list: 0.04 ms (1×) | 1.1× slower | gudhi ru small vector 1.6×, gudhi ru intrusive set 2.2×, gudhi ru list 2.3× |
| random-tiny | 484 | 4000 | 0.07 ms [0.07 ms, 0.08 ms] | gudhi ru intrusive list: 0.08 ms (1×) | 1.1× faster | gudhi ru small vector 1.7×, gudhi ru list 2.3×, gudhi ru intrusive set 2.3× |
| rips-small | 2451 | 240339 | 0.41 ms [0.40 ms, 0.45 ms] | gudhi ru intrusive list: 0.50 ms (1×) | 1.2× faster | gudhi ru small vector 1.7×, gudhi ru naive vector 2.2×, gudhi ru vector 2.4× |
| grid-small | 9283 | 1835877 | 0.95 ms [0.90 ms, 0.99 ms] | gudhi ru intrusive list: 1.01 ms (1×) | 1.1× faster | gudhi ru small vector 1.5×, gudhi ru list 2.0×, gudhi ru naive vector 2.1× |
| random-small | 2943 | 200000 | 0.50 ms [0.50 ms, 0.52 ms] | gudhi ru intrusive list: 0.69 ms (1×) | 1.4× faster | gudhi ru small vector 1.7×, gudhi ru naive vector 2.1×, gudhi ru vector 2.2× |
| strict-small | 2545 | 46695 | 0.82 ms [0.81 ms, 0.90 ms] | gudhi ru intrusive list: 1.69 ms (1×) | 2.1× faster | oineus 1.6×, gudhi ru small vector 1.7×, gudhi ru naive vector 1.9× |
| rips-medium | 52644 | 20439715 | 19.15 ms [17.69 ms, 20.03 ms] | gudhi ru intrusive list: 33.88 ms (1×) | 1.8× faster | gudhi ru small vector 1.5×, gudhi ru naive vector 1.7×, gudhi ru vector 1.8× |
| grid-medium | 85443 | 12826036 | 9.98 ms [9.83 ms, 11.09 ms] | gudhi ru intrusive list: 10.70 ms (1×) | 1.1× faster | gudhi ru small vector 1.6×, gudhi ru list 1.9×, gudhi ru naive vector 2.0× |
| random-medium | 43410 | 2000000 | 13.29 ms [12.38 ms, 13.94 ms] | gudhi ru intrusive list: 20.76 ms (1×) | 1.6× faster | gudhi ru small vector 1.6×, gudhi ru naive vector 1.8×, gudhi ru list 1.9× |
| strict-medium | 40922 | 2497025 | 43.70 ms [43.39 ms, 44.29 ms] | gudhi ru intrusive list: 125.02 ms (1×) | 2.9× faster | gudhi ru small vector 1.4×, gudhi ru naive vector 1.5×, gudhi ru vector 1.6× |

Geometric mean against the fastest other implementation of each row: 1.4× faster.

**Where we are not the fastest.** On one of the ten inputs (`rips-tiny`,
342 cells) GUDHI's RU matrix builds its decomposition 1.1× faster than ours
(0.04 ms against 0.05 ms); on three more (`random-tiny`, `grid-small`,
`grid-medium`) ours is ahead by 1.1× only. The reduction cannot use clearing in this form (the columns
that become zero are reduced to the end: the columns added to them are their
entries of U), and its working column is a general bit set; a working
column specialised for short columns, or a way to obtain the entries of U
of the cleared columns without reducing them, would be the place to look.
The initial decomposition is paid once per vineyard.

## The whole homotopy (decomposition, kinetic sort, vines)

| input | cells | our transpositions | ours | fastest other | its transpositions | ours against it |
|---|---:|---:|---:|---|---:|---|
| strict-small | 2545 | 46695 | 4.5 ms [4.2 ms, 4.7 ms] | dionysus2 homotopy u: 38.7 ms (1×) | 62565 | 8.6× faster |
| strict-medium | 40922 | 2497025 | 250.3 ms [241.4 ms, 258.7 ms] | dionysus2 homotopy u: 2160.3 ms (1×) | 3328957 | 8.6× faster |

Dionysus 2's own driver (`run_vineyard_linear_homotopy`) is the only other
homotopy driver found. Its timed call also converts its filtration object to
boundary columns, which ours has no equivalent of, and it makes more
transpositions than there are pairs to exchange (some pairs are exchanged
three times at one crossing time); both drivers return the vines as
segments, and its final pairing equals ours.

## WebAssembly

The same homotopy through the package's WebAssembly build (`vineyard(complex,
[f1])` of `dist/index.js` in Node 24.4.0, including the copy of the values
into the module and of the vines out of it; `wasm.mjs` in this folder), on the
two `strict-*` inputs above, with the native build timed again right after on
the same files (7 runs each, 1-minute load 3.2 to 6.3, 2026-11-15):

| input | cells | transpositions | WebAssembly | native | WebAssembly against native | against the fastest other (native Dionysus 2, table above) |
|---|---:|---:|---:|---:|---|---|
| strict-small | 2545 | 46695 | 5.5 ms [5.1 ms, 7.7 ms] | 4.2 ms [4.2 ms, 4.2 ms] | 1.3× slower | 7.1× faster |
| strict-medium | 40922 | 2497025 | 268.0 ms [264.3 ms, 285.8 ms] | 227.8 ms [226.2 ms, 237.0 ms] | 1.2× slower | 8.1× faster |

## Against recomputing from scratch with this package's reducer

| input | cells | one transposition (ours) | one recomputation | transpositions one recomputation pays for | the input's transpositions |
|---|---:|---:|---:|---:|---:|
| rips-tiny | 342 | 3.2 ns | 11 µs | 3492 | 3870 |
| random-tiny | 484 | 9.3 ns | 16 µs | 1721 | 4000 |
| rips-small | 2451 | 2.8 ns | 73 µs | 26011 | 240339 |
| grid-small | 9283 | 2.5 ns | 232 µs | 92603 | 1835877 |
| random-small | 2943 | 5.5 ns | 86 µs | 15471 | 200000 |
| strict-small | 2545 | 3.8 ns | 143 µs | 37113 | 46695 |
| rips-medium | 52644 | 2.6 ns | 1589 µs | 608987 | 20439715 |
| grid-medium | 85443 | 2.7 ns | 2326 µs | 875356 | 12826036 |
| random-medium | 43410 | 6.9 ns | 1344 µs | 195393 | 2000000 |
| strict-medium | 40922 | 4.0 ns | 3998 µs | 993967 | 2497025 |

"One recomputation" is `persistence_diagram_auto` of this package (the
reducer behind `persistence`, with clearing, the cheaper of homology and
cohomology) on the complex in the order reached, the median over five
points of the schedule; its pairing was equal to the maintained one at each
of them.

**Where the vineyard loses.** A transposition costs a few nanoseconds and a
recomputation a few hundred microseconds to a few milliseconds, so the
update is ahead only while the transpositions between two diagrams one
needs are fewer than the third column: about 1,700 to 3,500 on the tiny
inputs, 15,000 to 93,000 on the small, 195,000 to 1,000,000 on the medium.
Every homotopy input here has at least that many transpositions end to end
(`rips-tiny`: 3,870 against 3,492; `rips-medium`: 20.4 million
against 0.61 million): to get only the diagram at the end of such a
homotopy, recomputing it is faster, here by up to 34×. The update is the faster way when the diagram is needed at every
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
