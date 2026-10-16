# computePersistenceLandscape: where the time went, and the rewrite

> Since 2026-10-16 the C++ harness of this record (`archive/cpp:benchmarks/landscape/kernels.cpp`) and the C++
> it compared with (test/native, archive/cpp:rust/tda-core-c) are on the branch
> `archive/cpp` (tag `archive/cpp-2026-10-16`): `git show
> archive/cpp:benchmarks/landscape/<file>`. Main keeps its recorded outputs:
> `test/fixtures/landscape/` (`test/landscape.test.mjs`) and `rust/tda-core/tests/fixtures/representations_cpp/` (`representations_cpp_oracle.rs`). The record below is as of its date.

`computePersistenceLandscape` was the one comparison of a0addb98 slower than
Python (x0.86 against GUDHI's `representations.Landscape` at 200 pairs and 100
grid points, `benchmarks/python_comparison/RESULTS.md` as of a0addb98). This
page is the profile behind the rewrite (`archive/cpp:test/native/representations_reference.hpp`, the wrapper
in `src/persistent_cohomology.ts`) and the alternative that was measured and
not shipped. Inputs: the representation sweep of
`benchmarks/python_comparison` (its diagram generator, 10 to 30,000 pairs, the
grid size on the power law through S and L), level 2 unless stated. Apple M2
Ultra, Node v24.4.0, Emscripten 4.0.15, clang 21, 2026-10-05, other jobs
running (load 6 to 12).

## The definition, and what the implementations do with it

lambda_k(t) = the k-th largest of max(0, min(t - b, d - t)) over the finite
pairs (b, d), 0 when fewer than k pairs hold t strictly inside (b, d).

- **a0addb98** (historical `src/persistent_cohomology.cpp`): for every grid point, every
  pair's tent where b < t < d is collected into a fresh vector, sorted, and the
  level-th read: O(g (n + m log m)) for n pairs, g points and m tents at a
  point, one allocation per point. The wrapper pushed every pair (an object)
  and every point through embind, one call each, and read the result back one
  element at a time.
- **GUDHI 3.12** (`representations.Landscape`): a dense g x n matrix of
  `max(heights - |x - midpoints|, 0)`, then `np.partition` of every row and a
  sort of the top k: O(g n) arithmetic and memory, vectorized.
- **persim 0.3.8** (`PersLandscapeApprox`): every pair is first snapped to the
  grid, then its tent is walked over its run of grid points in Python,
  appending to a list per point; every list is sorted (all levels).
- **Now** (`archive/cpp:test/native/representations_reference.hpp`, written from the definition): the points
  are sorted once (a permutation, only when they are not ascending), each
  pair's tent covers one run of points found by two binary searches, and each
  point keeps its k largest tents: in two arrays for k = 1 and 2, in a
  descending buffer of k for k <= 16, and for higher levels one sweep over the
  points with an active list (pairs enter by bucket and leave lazily) and
  `std::nth_element`: O(n log g + s k), resp. O(n log g + s) for s (pair,
  point) incidences. The wrapper validates as before, keeps the pairs that
  carry a tent in one Float64Array (flat pairs read in place) and makes one
  call, `persistenceLandscapeFlat`.

Every value is one tent evaluated as `min(t - b, d - t)` in double precision,
so the order of the work cannot change a bit; the `(d - b) / 2` term the old
loop also put into the minimum never decided a value (rounding is monotone and
halving exact, so `min(fl(t - b), fl(d - t)) <= fl((d - b) / 2)`). Checked bit
for bit: `test/landscape.test.mjs` against a recording of a0addb98 (167 calls
in both diagram forms, levels 1 to 2^31 - 1, ties, unsorted and repeated
points, overflow, subnormal gaps, signed zeros; 47 refusals; the vector
export), `archive/cpp:test/native/test_landscape.cpp` against the point-by-point definition
under ASan/UBSan, and the `same` column below.

## The kernels alone (`archive/cpp:benchmarks/landscape/kernels.cpp`)

Microseconds per call, best of 5 batches of at least 100 ms; **old** is the
a0addb98 loop transcribed, **new** is `tdageom::persistence_landscape`;
`same`: every output bit equal. At 30,000 pairs the old loop was timed at
level 2 only.

| pairs | points | level | native old | native new | x | wasm old | wasm new | x | same |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---|
| 10 | 17 | 1 | 0.40 | 0.12 | 3.6 | 0.40 | 0.13 | 3.2 | yes |
| 10 | 17 | 2 | 0.40 | 0.16 | 2.9 | 0.40 | 0.16 | 2.6 | yes |
| 10 | 17 | 5 | 0.40 | 0.22 | 2.0 | 0.40 | 0.22 | 1.8 | yes |
| 10 | 17 | 20 | 0.40 | 0.02 | 25.8 | 0.40 | 0.01 | 30.3 | yes |
| 30 | 33 | 1 | 1.40 | 0.50 | 2.8 | 1.50 | 0.54 | 2.8 | yes |
| 30 | 33 | 2 | 1.40 | 0.56 | 2.5 | 1.50 | 0.59 | 2.6 | yes |
| 30 | 33 | 5 | 1.40 | 0.77 | 1.8 | 1.50 | 0.83 | 1.8 | yes |
| 30 | 33 | 20 | 1.40 | 0.46 | 3.0 | 1.50 | 0.50 | 3.0 | yes |
| 100 | 66 | 1 | 9.70 | 2.39 | 4.1 | 9.40 | 2.65 | 3.5 | yes |
| 100 | 66 | 2 | 10.0 | 2.89 | 3.4 | 9.50 | 3.04 | 3.1 | yes |
| 100 | 66 | 5 | 9.80 | 3.73 | 2.6 | 9.20 | 4.13 | 2.2 | yes |
| 100 | 66 | 20 | 9.90 | 1.81 | 5.4 | 9.20 | 1.81 | 5.1 | yes |
| 200 | 100 | 1 | 29.0 | 6.15 | 4.7 | 36.2 | 6.78 | 5.3 | yes |
| 200 | 100 | 2 | 29.2 | 7.68 | 3.8 | 37.5 | 8.09 | 4.6 | yes |
| 200 | 100 | 5 | 29.0 | 9.20 | 3.1 | 36.8 | 10.2 | 3.6 | yes |
| 200 | 100 | 20 | 27.6 | 5.20 | 5.3 | 36.6 | 6.41 | 5.7 | yes |
| 1,000 | 258 | 1 | 624.1 | 56.3 | 11.1 | 892.1 | 58.7 | 15.2 | yes |
| 1,000 | 258 | 2 | 622.5 | 68.9 | 9.0 | 881.8 | 66.3 | 13.3 | yes |
| 1,000 | 258 | 5 | 625.0 | 76.5 | 8.2 | 881.1 | 92.9 | 9.5 | yes |
| 1,000 | 258 | 20 | 622.8 | 168.1 | 3.7 | 886.8 | 167.6 | 5.3 | yes |
| 3,000 | 492 | 1 | 3,669 | 272.5 | 13.5 | 5,824 | 280.5 | 20.8 | yes |
| 3,000 | 492 | 2 | 3,664 | 297.1 | 12.3 | 5,801 | 304.0 | 19.1 | yes |
| 3,000 | 492 | 5 | 3,644 | 323.0 | 11.3 | 5,790 | 376.6 | 15.4 | yes |
| 3,000 | 492 | 20 | 3,691 | 891.7 | 4.1 | 5,789 | 948.6 | 6.1 | yes |
| 10,000 | 1,000 | 1 | 27,107 | 1,161 | 23.3 | 46,371 | 1,272 | 36.4 | yes |
| 10,000 | 1,000 | 2 | 26,922 | 1,350 | 19.9 | 46,440 | 1,392 | 33.4 | yes |
| 10,000 | 1,000 | 5 | 26,989 | 1,425 | 18.9 | 46,231 | 1,710 | 27.0 | yes |
| 10,000 | 1,000 | 20 | 26,806 | 5,912 | 4.5 | 46,523 | 6,339 | 7.3 | yes |
| 30,000 | 1,910 | 1 | - | 4,392 | - | - | 4,997 | - | yes |
| 30,000 | 1,910 | 2 | 172,843 | 5,565 | 31.1 | 292,508 | 5,865 | 49.9 | yes |
| 30,000 | 1,910 | 5 | - | 5,999 | - | - | 7,117 | - | yes |
| 30,000 | 1,910 | 20 | - | 32,353 | - | - | 34,905 | - | yes |

The old loop costs 1.3x to 1.7x more in wasm than natively (more the larger
the input); the new kernel about the same in both (1.39 ms against 1.35 ms at
10,000 pairs, level 2).

## The whole call, part by part (`profile.mjs`)

Warm calls (median of 5 batches of at least 200 ms), microseconds per call.

**a0addb98** (`--parts old`): the checks, one embind `push_back` per pair and
per grid point, the C++ loop alone, the result read back element by element.

```
pairs  grid |   call | checks | push pairs | push grid | C++ loop | read result
   10    17 |      3.98 |      0.03 |      1.85 |      0.57 |      0.73 |      0.46
   30    33 |      9.11 |      0.10 |      4.59 |      0.77 |      2.00 |      1.13
  100    66 |      29.6 |      0.30 |      14.0 |      1.13 |      10.4 |      2.16
  200   100 |      66.6 |      0.58 |      27.9 |      1.48 |      30.7 |      3.32
 1000   258 |     988.4 |      2.61 |     136.6 |      3.17 |     814.8 |      8.54
 3000   492 |    5430.9 |      8.77 |     405.8 |      5.43 |    4913.2 |      16.2
10000  1000 |   41664.9 |      27.4 |    1338.1 |      10.7 |   39947.1 |      33.8
30000  1910 |  275338.8 |      79.7 |    4245.2 |      20.0 |  269243.7 |      63.2
```

At 10 to 200 pairs most of the call was the boundary (0.13 us per pair
pushed); from 1,000 pairs on, the C++ loop.

**Now** (`--parts new`): the checks and the extraction into a Float64Array,
the module call alone (the copies in and out included), the conversion to a
plain array; and the TypeScript kernel of `ts_kernel.mjs` (the same algorithm
in JavaScript, not shipped) on the same input, checked bit for bit against the
module.

```
pairs  grid |   call | checks+extract | module call | to array | TS kernel path | TS same
   10    17 |      1.54 |          0.22 |        0.85 |      0.42 |           1.23 | yes
   30    33 |      2.47 |          0.35 |        1.43 |      0.66 |           1.96 | yes
  100    66 |      5.56 |          0.81 |        3.77 |      1.17 |           4.81 | yes
  200   100 |      12.0 |          1.42 |        8.78 |      1.73 |           9.75 | yes
 1000   258 |      83.0 |          6.76 |        71.8 |      4.19 |          103.2 | yes
 3000   492 |     340.5 |          17.0 |       319.9 |      7.38 |          457.5 | yes
10000  1000 |    1487.5 |          54.5 |      1438.3 |      15.8 |         2163.0 | yes
30000  1910 |    6054.0 |         165.2 |      5831.1 |      29.5 |         9197.4 | yes
```

## Why the kernel is in the module and not in TypeScript

The same algorithm as plain TypeScript (`ts_kernel.mjs`) needs no boundary.
Warm, its path without the checks is 13 to 21% faster than the whole module
call up to 200 pairs (the checks cost about as much as the difference), and
1.2x to 1.5x slower from 1,000 pairs on (the JIT's inner loop against clang's).
Cold it is slower too: before V8 has optimized a function its first calls run
in the interpreter and the baseline tiers, and the S/L protocol times exactly
those (calls 3 to 9 of a fresh process, each after a full garbage collection):
about 120 to 155 us at 200 pairs for the TypeScript path against 100 to 135 us
for the module call, which took 200 to 660 us before the rewrite (`--cold S`,
`--cold-ts S`):

```
this tree:
  computePersistenceLandscape, S (200 pairs, 100 points): first 30 calls of a fresh process, us each, a full gc before each: 853 143 111 115 107 103 107 110 112 108 106 66 51 59 55 44 46 36 33 34 44 51 43 43 38 34 37 35 33 34
TypeScript kernel:
  TypeScript kernel, S (200 pairs, 100 points): first 30 calls of a fresh process, us each, a full gc before each: 406 149 155 125 127 153 136 133 60 54 48 64 75 51 40 38 33 38 36 32 29 31 30 27 28 28 33 39 33 43
this tree, again:
  computePersistenceLandscape, S (200 pairs, 100 points): first 30 calls of a fresh process, us each, a full gc before each: 909 129 115 112 109 103 101 103 108 129 101 52 49 61 53 50 48 39 40 44 38 44 37 35 38 36 38 34 40 54
TypeScript kernel, again:
  TypeScript kernel, S (200 pairs, 100 points): first 30 calls of a fresh process, us each, a full gc before each: 423 176 123 153 142 142 130 119 55 59 51 59 45 78 32 33 35 29 39 29 29 33 34 30 34 31 28 35 33 39
a0addb98:
  computePersistenceLandscape, S (200 pairs, 100 points): first 30 calls of a fresh process, us each, a full gc before each: 1580 345 618 347 660 358 277 215 223 639 202 197 202 213 227 214 202 230 217 193 191 250 211 257 188 211 177 191 187 191
```

The difference is small either way below 1,000 pairs; one kernel was kept, in
the module, where `archive/cpp:test/native/test_landscape.cpp` also runs it.
