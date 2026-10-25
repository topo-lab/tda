# Zigzag persistence: what we ship, and what we cannot

Decision record. It answers three questions and closes one of them: what the
zigzag path in this package does and costs, why the fastest published
implementation cannot be used here, and what a faster licence-safe path would
cost to build.

**Speed figures in this record** are dated measurements made inside this repository
against the engines named, before the rule that each competitor is timed in its
fastest configuration, and were not independently reviewed. They are history, not
current claims. The reviewed zigzag figures (a Rips zigzag pipeline, at two sizes)
are in [`BENCHMARKS.md`](BENCHMARKS.md): there the zigzag stage is 1.74× faster than
Dionysus's `fast_zigzag`, the fastest other engine measured, at n = 200 and at
n = 1,000, where §6 found 3.5× to 16.6× against GUDHI's engine in its default
configuration.

The 2026-10-17 parser investigation and before/after measurements are in
the zigzag regression benchmark.
The parser reserves its operation columns from the record-length bound and
checks integer fields by an exact i32 round trip. The conversion, reduction,
bar order and validation messages are unchanged.

Every timing below was measured on this machine and this build. Nothing is
copied from a paper's own tables.

> **Status, 0.3.0.** One function, `zigzagPersistence(ops)`, with the
> operations made by `insertOp(cell, boundary, dim, value?)` and
> `removeOp(cell, value?)`. It returns the bars of `H_k` on operation indices
> as `indexPairs[k] = [birth, death, …]` (`Infinity` for a class alive after
> the last operation) and, when every operation has a value, on those values
> as `pairs[k]`; one reduction gives both. Since 2026-10-05, when GUDHI left
> the module, it runs the FastZigzag conversion of §5, reduced by persistent
> cohomology — the experiment §5.7 named — and the opt-in `*Fast` twins were
> folded in and removed that day. §6 records that change and its
> measurements.
>
> Since 2026-10-11 the module runs that engine's Rust port,
> `rust/tda-core/src/zigzag.rs`, reduced by the Rust reducer
> `rust/tda-core/src/persistence`: the same bars, order, values and error
> texts. The C++ files this document names, `archive/cpp:test/native/zigzag_fast.hpp` and
> `archive/cpp:test/native/twist_persistence.hpp`, were the native tests' oracles in
> test/native from 2026-10-11 and are on the branch `archive/cpp` (tag
> `archive/cpp-2026-10-16`) since 2026-10-16; their recorded outputs stay
> (`rust/tda-core/tests/fixtures/zigzag/`, `persistence/`). `benchmarks/rust_zigzag/README.md`
> records the port's differential run and timings.
>
> §1 to §5 (2026-09-09 and 2026-09-10) are kept as the record of how it was
> decided. They describe the GUDHI path in the present tense of their date,
> with the API and the files of that date: the two methods
> `computeZigzagPersistence` and `computeFilteredZigzagPersistence` returning
> bars as objects, `ZigzagOperation`, `createInsertOp` / `createRemoveOp`,
> `validateZigzagOperations`, `computePersistence` (then GUDHI's persistent
> cohomology on a simplex tree), `src/persistent_cohomology.ts` and
> `dist/persistent_cohomology.wasm`. None of these exists in 0.3.0;
> the migration table in `docs/DEVELOPMENT_HISTORY.md` (2026-10-10) maps each
> name to its replacement. §4's conventions
> still bind a further backend and are written for the 0.3 API.

---

## 1. What we ship today

### The path

Two entry points, one backend.

| Layer | Index path | Filtered path |
| --- | --- | --- |
| TypeScript | `computeZigzagPersistence` (`src/persistent_cohomology.ts:2670`) | `computeFilteredZigzagPersistence` (`src/persistent_cohomology.ts:2741`) |
| Validation | `validateZigzagOperations` (`src/types.ts:569`) | same |
| Marshalling | `operationsToFlat` (`src/types.ts:550`) into an embind `VectorDouble` | same |
| Embind | `computeZigzagPersistenceFromFlat` (historical `src/persistent_cohomology.cpp:2430`) | `computeFilteredZigzagPersistenceFromFlat` (historical `src/persistent_cohomology.cpp:2482`) |
| C++ | `computeZigzagPersistence` (`:2322`) | `computeFilteredZigzagPersistence` (`:2380`) |
| Backend | `Gudhi::zigzag_persistence::Zigzag_persistence<>` | `Gudhi::zigzag_persistence::Filtered_zigzag_persistence_with_storage<>` |

Both GUDHI classes are from GUDHI 3.11.0, are MIT (the header banner of
`gudhi/zigzag_persistence.h` and `gudhi/filtered_zigzag_persistence.h` reads
"which is released under MIT"), and are by Clément Maria and Hannah Schreiber.
GUDHI is already a declared dependency of this package
(`THIRD_PARTY_LICENSES.md`), so the zigzag path adds no licence obligation
beyond the one we already carry.

The algorithm is the one both headers cite as `\cite zigzag`: Clément Maria and
Steve Y. Oudot, "Zigzag Persistence via Reflections and Transpositions",
SODA 2015, pp. 181–199, DOI 10.1137/1.9781611973730.14. GUDHI states no
complexity bound for it anywhere in the module's documentation, which is part
of why §1 ends in a measurement rather than an estimate.

### What it accepts

A `ZigzagOperation[]` — a flat sequence of arrows, in filtration order:

```ts
interface ZigzagOperation {
  op_type: 0 | 1;      // 0 = insert, 1 = remove
  cell_id: number;     // integer, caller's own labelling
  boundary: number[];  // cell ids of the codimension-1 faces; [] for vertices and for removals
  dimension: number;   // 0 for vertices; 0 on removals, unused
  filtration: number;  // used by the filtered path only
}
```

`createInsertOp` / `createRemoveOp` (`src/types.ts:513`, `:533`) build these.
The array is serialised as `[op_type, cell_id, dimension, filtration,
boundary_size, boundary...]` per operation and pushed one `double` at a time
into an embind `VectorDouble`.

Accepted, and pinned by tests:

- **Arbitrary integer cell ids.** The ids need not be contiguous or ordered.
- **Unsorted boundaries.** `test/zigzag_differential.test.mjs` reverses the ids
  inside every boundary of every fixture and requires the same diagram.
- **Re-insertion of a removed id.** The `updown` fixture removes a whole upper
  layer and puts it back, several times, under the same ids.
- **Any interleaving of insertions and removals** that is a valid zigzag, i.e.
  a face is never inserted after a coface and never removed before one.

Rejected by `validateZigzagOperations`, before any WASM call: a non-array or
empty input, an `op_type` outside `{0, 1}`, a non-integer `cell_id`, a negative
`dimension` on an insertion, a boundary id never inserted, and a removal of a
cell never inserted.

### What it returns

`computeZigzagPersistence` returns `{ dimension, birth_index, death_index }`
per bar, where the indices are **operation indices into the input array**
(counting insertions and removals alike, from 0) and `death_index < 0` marks an
essential bar. Zero-length bars are reported. This matches GUDHI's own
convention: a cell is identified in a boundary by the number of the operation
that inserted it, and the shipped C++ maintains the `cell_id -> operation
index` map so callers do not have to.

`computeFilteredZigzagPersistence` returns `{ dimension, birth_value,
death_value }`, with `Infinity` for essential bars, and it is the filtration
values the caller supplied, copied through — never arithmetic on them. It
requires monotone filtration values (upstream: "it is just important that the
given filtration values are monotonous"). It **drops zero-length bars**:
`get_persistence_diagram(0., true)` keeps a bar only when
`death - birth > 0` (`gudhi/filtered_zigzag_persistence.h`, `_get_persistence_diagram`).
It also normalises endpoints, swapping them when `birth > death`, so a
decreasing filtration still yields intervals with `birth <= death`.

### Known edges, worth writing down

- **Z/2 only.** `gudhi/zigzag_persistence.h` carries a standing upstream TODO:
  "add the possibility of something else than Z2. Which means that the
  possibility of vineyards without Z2 also needs to be implemented. The theory
  needs to be done first." Unlike `computePersistence`, there is no coefficient
  field parameter, and there is no near-term prospect of one upstream.
- **The filtered class stores everything.** We use
  `Filtered_zigzag_persistence_with_storage`, whose own documentation says the
  barcode "and other values are stored during the whole process and not
  removed. It is therefore suited for smaller filtrations where the clean ups
  produce a higher overhead than the memory consumption." GUDHI also ships a
  streaming `Filtered_zigzag_persistence` that emits bars through a callback
  and is the variant intended for large filtrations. We do not use it. That is
  a one-file change inside the existing dependency, and it is the cheapest
  thing on this page (see §3).
- **Invalid input past the validator is not detected.** The C++ index path
  keeps the `cell_id -> operation index` mapping of a cell after it is removed,
  and silently skips a boundary id it has never seen. So a filtration that
  inserts a coface whose face has already been removed — not a valid zigzag —
  produces a diagram rather than an error. `validateZigzagOperations` does not
  catch it either, because it never retires an id from its "inserted" set (it
  cannot: re-insertion is legal). Every fixture here is a valid zigzag, so this
  is a robustness gap, not a correctness bug in any supported use.
- **Marshalling is one `push_back` per double.** It is measured below and it is
  not the problem.

### Is it right?

Yes, as far as 33 tests can say. `test/zigzag_differential.test.mjs` checks, on
ten generated filtrations over five committed point clouds:

- the index and filtered entry points agree bar for bar (exactly, including
  zero-length bars, when the filtration value is the operation index);
- the number of bars alive after operation *t*, per dimension, equals the Z/2
  Betti number of the complex present at *t* — computed in the test by boundary
  matrix rank over Z/2, with no persistence code involved, at 24+ sampled
  operations per fixture;
- an insert-only filtration pushed through the zigzag API reproduces
  `computePersistence` (GUDHI persistent cohomology — a different algorithm on
  the same input) exactly;
- reversing the ids inside every boundary changes nothing;
- both GUDHI documentation examples give the documented bars.

Nothing in the measurement below suggests the shipped path is wrong. It is
slow, which is a different problem.

### What it costs

Measured with `node --expose-gc benchmarks/benchmark_zigzag.mjs`, 2 warmup
iterations and the median of 5, on:

- **Machine:** Apple M2 Ultra, 128 GB, darwin 25.5.0, Node v24.4.0.
- **Build:** `dist/persistent_cohomology.wasm` built 2026-09-09T13:55:13Z,
  release, C++20, Emscripten 4.0.15, GUDHI 3.11.0.
- **Run:** 2026-09-09T15:03:18Z, with nothing else running. An earlier run of
  this document's was discarded on discovering it had overlapped a second
  benchmark process; the two agreed anyway. Bar counts here are identical, case
  for case and in both entry points, to the run recorded in
  `benchmarks/benchmark_results_zigzag.json`, and the times agree with it to
  within 12% on every case.

Three filtration shapes, all from `test/fixtures/zigzag_filtrations.mjs`:
`window` is a sliding-window Rips zigzag (every cell in once and out once, a
small resident complex, a long sequence), `updown` oscillates the radius and
re-inserts the cells it removed (the whole complex is resident), `insert` puts
a plain filtration through the zigzag API so the zigzag overhead over standard
persistence is measured rather than estimated.

| case | shape | simplices | ops | max resident | bars | filtered (ms) | index (ms) | core (ms) | µs/op | `computePersistence` (ms) | Ripser H0–H1 (ms) |
| --- | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| noisy_circle_2d r=0.6 w=20 | window | 1109 | 1759 | 313 | 424 | 3.2 | 3.0 | 2.4 | 1.80 | – | – |
| sphere_3d r=0.5 w=50 | window | 1309 | 2247 | 371 | 151 | 5.0 | 5.6 | 4.5 | 2.24 | – | – |
| dense_ring_sparse_ring_3d r=0.4 w=80 | window | 18601 | 15180 | 1790 | 4507 | 42.7 | 42.0 | 37.5 | 2.81 | – | – |
| circle n=200 r=0.3 w=40 | window | 9319 | 16467 | 1619 | 5499 | 44.7 | 41.3 | 37.9 | 2.71 | – | – |
| circle n=400 r=0.2 w=60 | window | 32891 | 60266 | 4426 | 22592 | 228.2 | 228.8 | 211.4 | 3.79 | – | – |
| circle n=800 r=0.1 w=80 | window | 63872 | 120696 | 6131 | 44167 | 514.9 | 526.0 | 484.6 | 4.27 | – | – |
| circle n=400 r=0.3 w=120 | window | 73797 | 123271 | 20160 | 56928 | 830.9 | 839.8 | 822.0 | 6.74 | – | – |
| circle n=1600 r=0.05 w=100 | window | 106789 | 206174 | 6710 | 71537 | 1127.7 | 1187.0 | 1435.0 | 5.47 | – | – |
| circle n=800 r=0.15 w=200 | window | 144659 | 250977 | 34435 | 113162 | 2027.9 | 2029.1 | 1979.0 | 8.08 | – | – |
| circle n=1600 r=0.08 w=160 | window | 311853 | 589528 | 30137 | 248332 | 7199.7 | 7231.4 | 7264.4 | 12.21 | – | – |
| circle n=200 r=0.3 lo=0.2 ×3 | updown | 9319 | 34674 | 9319 | 13291 | 55.7 | 59.5 | 49.1 | 1.61 | – | – |
| dense_ring_sparse_ring_3d r=0.4 lo=0.3 ×3 | updown | 18601 | 59536 | 18601 | 26646 | 110.2 | 114.8 | 98.6 | 1.85 | – | – |
| circle n=400 r=0.2 lo=0.15 ×3 | updown | 32891 | 103891 | 32891 | 46397 | 227.9 | 253.3 | 199.7 | 2.19 | – | – |
| circle n=800 r=0.1 lo=0.05 ×5 | updown | 63872 | 508202 | 63872 | 198915 | 971.1 | 1002.1 | 936.8 | 1.91 | – | – |
| circle n=800 r=0.15 lo=0.1 ×3 | updown | 144659 | 548594 | 144659 | 256195 | 1508.9 | 1630.6 | 1557.3 | 2.75 | – | – |
| circle n=200 r=0.3 | insert | 9319 | 9319 | 9319 | 5904 | 26.1 | 25.7 | 21.4 | 2.80 | 16.1 | 1.2 |
| circle n=400 r=0.2 | insert | 32891 | 32891 | 32891 | 23527 | 109.4 | 109.5 | 100.2 | 3.33 | 54.6 | 3.0 |
| circle n=800 r=0.1 | insert | 63872 | 63872 | 63872 | 45576 | 202.7 | 215.5 | 216.1 | 3.17 | 116.6 | 7.6 |
| circle n=800 r=0.15 | insert | 144659 | 144659 | 144659 | 116075 | 726.4 | 668.8 | 599.9 | 5.02 | 248.8 | 10.3 |

`core (ms)` is the embind call on a `VectorDouble` built outside the timer, so
`filtered − core` is meant to isolate JS-side marshalling. `bars` is the
filtered path's count; the index path reports more, because it keeps
zero-length bars (424 against 943 on the first row, 248,332 against 306,223 on
the largest).

What the table says:

- **Cost per operation is not constant, and it is not predicted by the
  operation count.** It runs from 1.61 µs to 12.21 µs, a 7.6× spread, so
  extrapolating linearly from a small case underestimates a large one. Nor is
  it predicted by the resident complex size: the 589,528-operation `window`
  case costs 12.21 µs/op with 30,137 cells resident, while the
  508,202-operation `updown` case costs 1.91 µs/op with 63,872 — twice the
  complex, six times cheaper per operation. What separates them is the shape.
  Within `window`, µs/op climbs steadily with scale (1.80 → 12.21); within
  `updown` it is nearly flat (1.61 → 2.75) all the way to 548,594 operations.
  In `window` every one of the 311,853 simplices enters and leaves exactly
  once, so the reduction never sees the same cell twice; in `updown` the same
  63,872 cells cycle in and out in filtration order. **Measure the shape you
  actually have; do not extrapolate across shapes.**
- **The bridge is below the noise.** `filtered − core` ranges from −27% to
  +25% of the call across the table and is negative on four rows, which means
  the quantity it is supposed to measure is smaller than the run-to-run
  variation of the measurement itself. That is the finding: JS-side marshalling
  is not resolvable at any size here, so it is not where the seconds are, and
  rewriting the flat-array bridge would buy nothing.
- **Zigzag costs 1.6× to 2.9× standard persistence on the same filtration.**
  On the insert-only cases, where the two compute the same diagram: 26.1 ms
  against 16.1 ms at 9,319 simplices, and 726.4 ms against 248.8 ms at 144,659.
  Against Ripser on the same points — a different amount of work, H0–H1 only
  and no simplex tree, shown as the fastest standard-persistence path we have
  — the ratio is 22× to 70×.
- **It becomes unpleasant between 30,000 and 55,000 operations.** That is where
  the call crosses 100 ms, the budget for anything that runs while a user is
  waiting: `window` and `insert` cross near 30,000 (16,467 ops take 45 ms;
  32,891 take 109 ms; 60,266 take 228 ms), `updown` nearer 55,000 (34,674 take
  56 ms, 59,536 take 110 ms). At a quarter of a million operations it is a
  2-second call and at 589,528 a 7.2-second one. The WASM module is
  single-threaded and the call is synchronous, so on a main thread that is a
  7-second freeze, not a 7-second wait.

Memory is not the binding constraint at these sizes, and the benchmark's
`heap_mb` column does not measure it: this build exports neither `HEAPU8` nor
`wasmMemory`, and Node's `arrayBuffers` accounting reports a flat ~1.1 MB
regardless of case, so that column should be read as "no signal". Measured
instead as process RSS growth across the `computeFilteredZigzagPersistence`
call alone, one case per process: **+27 MB** on the 589,528-operation `window`
case, **+46 MB** on the 120,696-operation `window` case, **+166 MB** on the
508,202-operation `updown` case, whose whole 63,872-cell complex stays resident
and whose stored barcode is 198,915 bars. Single samples, allocator dependent,
and an upper bound on what the reduction itself holds — enough to say memory is
not what makes this path unpleasant, not enough to budget with.

---

## 2. Why the fastest published implementation is not available to us

This package is MIT, and SPEC.md NFR-1 says every statically linked dependency
must stay permissive: "adding a GPL or LGPL dependency to the WASM build is a
spec violation, not an implementation detail." The four fastest or most
prominent zigzag implementations all fail that test, each for its own reason.
The reasons are written out here so that nobody has to re-derive them.

**FZZ / FastZigzag (Dey and Hou) — academic use only, redistribution
forbidden.** `github.com/taohou01/fzz` has no `LICENSE` or `COPYING` file at
all; the GitHub licence API returns `null`. The only grant is a paragraph in
the README, verbatim:

> This software was developed (and is copyrighted by) the CGTDA research group
> at Purdue University. Please do not redistribute this software. This program
> is for academic research use only. This software uses the Boost and phat
> library, which are covered under their own licenses.

The mirror `github.com/TDA-Jyamiti/fzz` carries the identical paragraph and
also has no licence file. "Academic research use only" and "please do not
redistribute" are each independently fatal here: we are a product, not
academic research, and shipping a `.wasm` *is* redistribution. So FZZ must not
be vendored, must not be linked, must not be transcribed, and must not be
translated line by line into C++ or into any other language. It may be read.

The *paper* is a different object and is not restricted: Tamal K. Dey and Tao
Hou, "Fast Computation of Zigzag Persistence", ESA 2022,
DOI 10.4230/LIPIcs.ESA.2022.43, arXiv:2204.11080, published by Dagstuhl under
**CC BY 4.0**. Implementing a published algorithm from its paper is exactly
what this repository already does for the wing complex, the ellipsoidal Čech
complex, the box filtration and the volume-optimal cycles
(`THIRD_PARTY_LICENSES.md`). Algorithms are not copyrightable; that
implementation is.

**HomCloud — GPL-3.0-or-later.** Its `LICENSE` opens "This software (HomCloud)
is distributed under GPL version 3, or any later version", and the project page
repeats it: "HomCloud is distributed under GPL 3 or any later version." Its own
bundled dependencies include PHAT under LGPLv3. We already treat HomCloud this
way elsewhere in this repo — the volume-optimal-cycle fixtures are generated by
running HomCloud out of tree and committing the numbers, never its code
(`THIRD_PARTY_LICENSES.md`, `scripts/generate_homcloud_volume_fixtures.py`).
The same rule applies to any zigzag it grows.

**RuCPD — GPL-3.0-or-later, and it vendors FZZ.** The project is on Bitbucket
(`bitbucket.org/tda-homcloud/rucpd`), a Rust implementation of connected
persistence diagrams. Its `LICENSE` begins "RuCPD - A connected PD computation
software / Copyright (C) 2024 Ippei Obayashi and Ken Nakashima / This program
is free software: you can redistribute it and/or modify it under the terms of
the GNU General Public License … version 3 of the License, or (at your option)
any later version." Its `.gitmodules` pulls
`https://github.com/TDA-Jyamiti/fzz.git` into `external_projects/fzz`, so it
carries both blockers at once: copyleft we cannot take, wrapped around code we
are not allowed to redistribute.

**giotto-ph — AGPL-3.0.** `LICENSE` reads "Licensed under the GNU Affero
General Public License", followed by the full AGPLv3 text; the README says
"``giotto-ph`` is distributed under the AGPLv3 license"; `setup.py` sets
`LICENSE = "GNU AGPLv3"`. GitHub reports `NOASSERTION` only because L2F
prepended a "contact us for a different distribution licence" note to the
file. AGPL is stricter than GPL for us, not looser, because this code would run
behind a web front end.

None of these is a close call, and none of them is going to change. Do not
reopen this without a written licence grant from the copyright holder in hand.

**What is available.** GUDHI's `Zigzag_persistence` module — the one we already
use — is plain MIT with no CGAL dependency: the GUDHI package list entry reads
"Zigzag Persistent Homology … Introduced in: GUDHI 3.11.0. Copyright: MIT",
with none of the "(GPL v3)" marker that GUDHI applies to its CGAL-bound
packages. Ripser is MIT and was then vendored (removed 2026-10-05, `docs/RIPS_REPRESENTATIVES.md`). And Dionysus 2
is permissive — see the next section, because that turns out to be the
interesting fact on this page.

---

## 3. The licence-safe options, ranked

### First, a correction to the premise

The obvious plan is: convert the zigzag filtration to a standard one, then
reduce it with the fast machinery already in this repository, meaning the
vendored Ripser. **That does not work, and it is worth being explicit about
why, because the idea is attractive and wrong.**

Ripser is not a persistence reducer that takes a boundary matrix. Its entry
points take a point cloud or a dense distance matrix
(`computeRipsPersistenceRipser`, `computeRipsPersistenceRipserFromDistanceMatrix`
at the time of this study, removed on 2026-10-05; since then Rips persistence
is the Rust core, `ripsPersistence` since 0.3.0, which has the same property),
and its speed comes precisely from *not* being given a complex: it enumerates
Vietoris–Rips cofacets implicitly from the distance data and exploits apparent
and emergent pairs that exist because the filtration is Vietoris–Rips. Hand it
an arbitrary cell complex with explicit boundaries and there is no API to
accept it and no algorithm left to run. The 22×–70× we measure against Ripser
in §1 is the gap between "zigzag on an explicit complex" and "H0–H1 on a point
cloud with no complex at all" — it is not a speedup available by conversion.

The reducer a converted filtration would need is a general boundary-matrix
reduction, and **we do not expose one**. `computePersistence` takes simplices
identified by their vertex sets and builds a GUDHI `Simplex_tree`; the
FastZigzag conversion produces a Δ-complex in which several distinct cells
share the same vertex set, which a simplex tree cannot represent. So any
version of this plan begins by exposing a boundary-matrix reducer. GUDHI's
`persistence_matrix::Matrix` is already compiled into this binary — the zigzag
classes use it — so that is a binding, not a new dependency. It is still work,
and it is work that must happen before the conversion buys anything.

### The ranking

**1. Keep the current backend. Cost: zero.**

It is correct as far as 33 tests can establish, it is MIT inside a dependency
we already carry, and it is fast enough for anything under about 30,000
operations. Everything below is a bet against that ceiling.

**2. Switch the filtered path to GUDHI's streaming class. Cost: about a day.**

We call `Filtered_zigzag_persistence_with_storage`, which upstream describes as
"suited for smaller filtrations". GUDHI also ships `Filtered_zigzag_persistence`,
which streams bars through a callback and discards what it no longer needs; the
index path already uses the streaming variant of the unfiltered class. Changing
one type and collecting bars from a callback stays entirely inside the existing
MIT dependency.

Be honest about what it buys: **memory, not time.** In §1 the filtered and
index paths are within a few percent of each other on every case, so storage is
not what costs the seconds. Do this if the +166 MB on the half-million-operation
`updown` case becomes a problem in a browser tab. Do not do it expecting speed.

**3. Vendor Dionysus 2's fast zigzag. Cost: a one-week build spike, then two
to four weeks if the spike passes.**

**Dionysus 2's licence, as found in its own repository:** `LICENSE.txt` at the
root of `github.com/mrzv/dionysus` is a **modified (3-clause) BSD** agreement,
"Dionysus Copyright (c) 2017, The Regents of the University of California,
through Lawrence Berkeley National Laboratory (subject to receipt of any
required approvals from the U.S. Dept. of Energy). All rights reserved.",
followed by the three standard BSD conditions and a *voluntary* enhancements
grant-back paragraph — the same shape of clause already accepted here for
Ripser (and, while it was vendored, for Hera). `LEGAL.txt` adds the standard US Department of Energy
government-purpose notice. The documentation says it plainly: "Modified BSD
license (because GPL causes too many problems in academic software)."

That is permissive and MIT-compatible, and it changes the question that was
asked. Dionysus 2 is not merely an algorithm reference to study before a
clean-room. **It contains a permissively licensed implementation of the
FastZigzag idea itself.** `include/dionysus/zigzag-cone.h` provides
`make_zigzag_cone` and `init_zigzag_diagrams`; the Python API exposes
`d.fast_zigzag(simplices, times)` and `d.apex(...)`; the tutorial page "Fast
Zigzag and Apex Representatives" says "Dionysus can compute zigzag persistence
via extended persistence and in the process recover apex representatives" and
cites arXiv:2204.11080 — the Dey–Hou paper — and arXiv:2502.17704, "Apex
Representatives" by Dey, Hou and Morozov. So the algorithm reaches us under
BSD, written by a third author, without any contact with the Purdue code.

The vendoring surface is unusually small. `zigzag-cone.h` is about 90 lines,
header-only, and its only `#include`s are `<cassert> <limits> <map> <string>
<vector>` — no Boost, no Dionysus header. It is generic over its template
parameters (`LinkedFiltration`, `Filtration`, `Times`, `ReducedMatrix`,
`Diagram`), needing only a cell type exposing `Vertex` and `Data` and a
reduced-matrix type exposing `Index`. Whether it can be instantiated against
our own types without dragging in Dionysus's filtration, chain and field
templates is exactly what the spike must answer, and it is the only question
that matters. Everything else — Boost ≥ 1.55, GCC ≥ 5.4 upstream, Emscripten
4.0.15 here — is ordinary vendoring risk of the kind `third_party/hera` and
`third_party/ripser` already absorbed.

**4. Clean-room from the paper. Cost: option 3's reducer and readback work,
plus writing the conversion — a month or two, and a correctness risk option 3
does not carry.**

The ESA 2022 paper is CC BY 4.0, so implementing it from the text is
legitimate, and this repository has done exactly that four times over (the wing
complex, the ellipsoidal Čech complex, the box filtration, volume-optimal
cycles). But it is now the *fallback*, not the plan: option 3 obtains the same
algorithm under a licence we can take, from code someone else has already
debugged. Reach for the paper only if the spike in option 3 fails — and then
the thing to write is the logic of those ~90 lines against our own types, from
the paper's Sections 2–3, not the whole of FZZ. The conversion is the small
part; the boundary-matrix reducer, the readback and keeping a second backend
correct forever are the rest, and they are the same in both options.

### What the conversion must preserve

Whichever of 3 or 4 is taken, the conversion is the part that must be right,
and these are the properties a test must hold it to:

1. **Repetition becomes distinctness.** The paper's step 1 makes the filtration
   *non-repetitive* — verbatim, "We call F as non-repetitive if whenever a cell
   σ is deleted from F, the cell σ is never added again" — by treating "each
   repeatedly added simplex … as a different cell in the Δ-complex". Our
   `updown` fixture removes a whole upper layer and puts it back three or five
   times, so it is precisely the repetitive case, and it is where a conversion
   that reuses the original cell id silently produces a plausible wrong answer.
2. **Δ-complex, not simplicial complex.** Distinct cells share vertex sets. Any
   representation keyed by vertex set — a GUDHI `Simplex_tree`, our
   `SimplexData` list, the fixture generator's `idOf` map — cannot hold the
   converted complex. This is the reason option 3/4 needs a boundary-matrix
   reducer and cannot reuse `computePersistence` as it stands.
3. **The barcode maps back exactly.** The conversion is a series of diamond
   switches, never executed but written down directly, and each one shifts
   indices. The readback must land every bar on the right *input operation
   index*, in the right dimension, with essential and finite bars classified
   correctly — the up-down and extended-persistence steps move classes between
   those two categories in both directions. Off-by-one here produces a barcode
   that passes any "looks like a barcode" check and fails §4's Betti oracle,
   which is the point of that oracle.
4. **Z/2, and the boundaries of the copies.** Boundary faces must resolve to
   the copy present at that arrow, not to the original cell.
5. **Our endpoint conventions**, as spelled out in §4: zero-length bars kept in
   the index form, dropped in the value form; values copied through, never
   recomputed.

### What it would be worth, from our own numbers

`computePersistence` in §1 sustains a strikingly flat **1.7 µs per simplex**
across four sizes (16.1 ms at 9,319; 54.6 at 32,891; 116.6 at 63,872; 248.8 at
144,659), and that figure *includes* building the simplex tree. The FastZigzag
conversion yields a filtration of the same length as the input, which the
up-down and extended-persistence steps then roughly double: call it 0.6–1.2
million cells for our 589,528-operation case. At 1.7 µs/cell that is **1.0–2.0
seconds against the 7.2 seconds we measure** — a factor of three to seven.

That is the honest expectation, and it is smaller than the speedups the
FastZigzag paper reports against other zigzag implementations, because it is
anchored to the throughput of the reducer *we* would actually feed rather than
to theirs. It is not nothing — three to seven times would move the interactive
ceiling from 30,000–55,000 operations to somewhere near 150,000 — but it is
not the difference between impossible and possible, and it costs a dependency
plus a boundary-matrix reducer plus a second backend to keep correct forever.

### Recommendation

> **Superseded on 2026-09-10 by section 5, which built the spike.** The
> recommendation below is kept as written because section 5 is a verdict on
> it: the spike was built, it did not fail to compile, and what it found was
> not the 3x-7x predicted here but a result that depends on the shape of the
> filtration. Read section 5 for what to do now.

**Keep the GUDHI backend and build nothing, until a shipped feature actually
puts more than about 30,000 zigzag operations on a path a user waits for; on
that day, spend one week on a build spike vendoring Dionysus 2's
`zigzag-cone.h` under its modified BSD licence — not a clean-room from the
paper, because the algorithm is already available to us under a licence we can
take.**

What would change that:

- **The spike fails to build.** If `zigzag-cone.h` cannot be instantiated
  against our types without pulling in a large slice of Dionysus's template
  machinery, or if that slice will not compile under Emscripten 4.0.15, then
  ninety lines from a CC-BY paper is a smaller job than fighting the headers,
  and option 4 becomes the plan.
- **The reducer disappoints.** If a boundary-matrix reducer on the converted
  Δ-complex runs slower than about 2× `computePersistence`'s measured
  1.7 µs/cell — plausible, since Δ-complex boundaries from the coning step are
  denser than Rips boundaries — the whole exercise buys under 2× and should be
  dropped rather than finished.
- **The requirement is a field, not a size.** GUDHI's zigzag is Z/2 only, with
  a standing upstream TODO and no theory yet for vineyards over other fields;
  FastZigzag's reduction is Z/2 as well. If what a product needs is zigzag over
  Z/p, none of the options on this page helps and it is a different project.
- **Memory, not time, turns out to be the wall.** Then option 2 is the whole
  answer and costs a day.

Anything else — a new benchmark that is 10% faster, a tidier bridge, a
rewritten `operationsToFlat` — is not a reason to reopen this. Marshalling is
under 10% of the call on most cases and the algorithm is all of the rest.

---

## 4. The test a future backend must pass

> **Partly historical since 2026-09-10.** The second backend arrived (section 5)
> and the harness was changed the way this section recommends: every check now
> loops over `BACKENDS` rather than using `BACKENDS[0]`, and the filtered
> comparisons loop over `FILTERED_BACKENDS`. What the section still says, and
> what a further backend still has to satisfy, is the conventions and the
> tolerance below. Those are unchanged in substance; since 0.3.0 they are
> stated in the shapes `zigzagPersistence` returns (`Infinity`, not a negative
> index, for an essential bar).

`test/zigzag_differential.test.mjs` is written to take further backends. It had
one when this was written, so it compared the shipped backend against its other
entry point and against independent invariants. Adding a backend is three lines;
making the comparison mean something is the rest of this section.

### Wiring

In the `before()` hook:

```js
BACKENDS.push({ name: '<new backend>', run: (ops) => newZigzag(ops).indexPairs });
FILTERED_BACKENDS.push({ name: '<new backend, filtered>', run: (ops) => newZigzag(ops).pairs });
```

`run` takes the operations (`ZigzagOp[]`, made by `insertOp` and `removeOp`)
and returns the bars in the shape `zigzagPersistence` returns them: in the
**index form**, one array per dimension, `indexPairs[k] = [birth, death, …]`,
the death `Infinity` for an essential bar; in the value form, `pairs[k]` on
the operations' values. Every case then runs for every backend, and `same()`
compares every pair.

### Which checks reach a second backend, and which do not

When this was written only the first test looped over `BACKENDS`; the
Betti-number oracle, the boundary-reversal test and the `computePersistence`
comparison all used `BACKENDS[0]`, and the filtered comparisons used the
shipped `computeFilteredZigzagPersistence`. An implementer who appended a
backend would have got pairwise agreement with the shipped one and nothing
else, and **pairwise agreement alone proves only that two implementations share
their mistakes.**

The second of the two remedies this section proposed — loop over `BACKENDS`
rather than reorder it — is the one that was taken in section 5. So a third
backend appended to `BACKENDS` (index form) and `FILTERED_BACKENDS` (value
form) now gets every oracle for free, and nothing further needs doing here.

### Conventions that must match

1. **Indices are operation indices.** Birth and death are positions in the
   input `ops` array, counting removals, from 0. Not cell ids, not step
   numbers, not "insertion number".
2. **Essential bars are reported, with death `Infinity`** (a negative death
   index before 0.3.0). A backend that omits them fails the Betti check
   immediately: essential classes are alive.
3. **Zero-length bars are reported in the index form.** They are dropped only
   when mapping to filtration values (`valueForm`, and `pairs` in
   `zigzagPersistence`), and the harness does that itself.
4. **Multiplicity matters.** `same()` compares sorted lists element by element,
   so a repeated bar must be repeated.
5. **Boundary order is not input.** The reversal test requires it.
6. **Ids may repeat after removal**, and a removal carries only its cell id
   and, optionally, its value (`removeOp(cell, value?)`: no boundary, no
   dimension).
7. **Z/2.** The oracle is a Z/2 rank computation. A backend over another field
   agrees on these fixtures — they are Rips complexes of small planar and
   spherical clouds, where nothing torsional appears — but the harness would
   not detect a divergence, so it is not evidence for another field.
8. **Dimensions 0, 1, 2.** The Betti oracle checks those. Bars in higher
   dimensions are still compared between backends but have no independent
   check here.

### Tolerance

**Exact equality. There is no tolerance.**

In the index form both endpoints are integers. In the value form the endpoints
are filtration values the caller supplied, copied through the backend without
arithmetic, so they compare exactly as `double`s. A backend that stores
filtration values in single precision — Ripser does, and a converted-filtration
backend built on it would inherit that (`docs/RIPS_REPRESENTATIVES.md`, history; "Ripser stores
filtrations as `float`") — does not meet the contract as written. It has two
honest options: return index-form bars only and let the harness map them to
values, or the contract gets a documented tolerance and this paragraph gets
rewritten. Silently relaxing `same()` to an epsilon comparison is the wrong
answer; it would also stop the harness from noticing an endpoint that is off by
one operation.

### Cost of running it

The ten fixtures are built from committed clouds through `ripsComplex` and
are small by design — the largest is the `sphere_3d` sliding window. The
whole file runs in a few seconds. Scale lives in
`benchmarks/benchmark_zigzag.mjs`, which shares the same generators
(`test/fixtures/zigzag_filtrations.mjs`), so a second backend is timed on
exactly the filtrations it is pinned on.

---

## 5. The spike, 2026-09-10

Section 3 recommended spending a week on a build spike "on the day" a shipped
feature put more than about 30,000 zigzag operations on a path a user waits
for. That day was brought forward by a decision to build it now, with the
Dionysus-vendoring mandate lifted: vendor if the licence and the fit are right,
implement from the paper if they are not, and measure honestly either way.

This section records what was built, what it cost, what it bought, and what
should happen to it. It supersedes nothing above; sections 1-4 are still the
description of the shipped backend and are unchanged.

### 5.1 Is FastZigzag still the algorithm to copy?

Yes, for general zigzag filtrations, as of September 2026. The literature was
re-checked rather than assumed, because section 3's ranking was written on the
assumption that the 2022 paper was still the frontier.

- **Nothing published in 2023-2026 computes a general zigzag barcode faster.**
  The full citation graph of arXiv:2204.11080 (30 citing papers) contains no
  competing barcode algorithm. What it contains is a series of follow-ups that
  build *on top of* FastZigzag: zigzag vineyards (Dey and Hou, SoCG 2024,
  arXiv:2307.07462, which explicitly reuses FastZigzag's "half-way constructed
  up-down filtration"), a fast algorithm for zigzag *representatives* (Dey, Hou
  and Morozov, SODA 2025, DOI 10.1137/1.9781611978322.116; journal version
  Algorithmica 88, 2026, DOI 10.1007/s00453-026-01386-4), apex representatives
  (SoCG 2025, DOI 10.4230/LIPIcs.SoCG.2025.40, arXiv:2502.17704) and updating
  those representatives (arXiv:2607.16153, July 2026, preprint). That last one
  states the position plainly in its own introduction: "Computation of zigzag
  persistence has progressed in recent years... The major efficiency gap now
  lies in the updating of zigzag representatives." The barcode problem is
  treated as settled.
- **No asymptotic improvement.** The 2026 Algorithmica paper still cites
  O(m^omega) (Milosavljevic, Morozov and Skraba, SoCG 2011,
  DOI 10.1145/1998196.1998229) as the state of the art for the zigzag barcode.
- **Faster on restricted inputs, not on ours.** Zigzag persistence *on graphs*
  is O(m log m) (Dey, Hou and Parsa, WADS 2023, arXiv:2302.12796), improving
  their own near-linear SoCG 2021 result; and a 2026 preprint on binary video
  (arXiv:2606.30490, ZigVid, MIT) reports 147x-6953x over a Dionysus-backed
  cubical pipeline by reducing to that graph algorithm. Both are H0/H1 on
  restricted inputs. Neither is a general simplicial zigzag, which is what this
  API accepts.
- **The exploitable headroom is the reducer, and the paper says so.**
  FastZigzag's argument is that converting the zigzag to a *standard*
  filtration makes "any existing or future improvements on standard persistence
  computation" apply for free. The reference implementation (fzz) reduces with
  PHAT, single-threaded, last touched 2019. No published work swaps a better
  backend in behind the conversion. That is the gap this spike aims at.
- **No 2023-2026 paper re-benchmarks fzz against GUDHI's zigzag module**, which
  only appeared in GUDHI 3.11.0 (2025-02-21). The comparison in section 1
  against a conversion path does not exist in the literature; it exists here.

Sources for the above are the arXiv and DOI records named inline, read on
2026-09-10.

### 5.2 Which route: vendor Dionysus 2, or implement the paper?

**Implemented from the paper. Nothing is vendored, and no licence obligation is
added.** The Dionysus route was assessed properly first, and the licence was
never the problem.

Dionysus 2 (`github.com/mrzv/dionysus`, commit
`a1703fe977f85540fa05b56e59192ba936173779`, 2026-09-02) is modified 3-clause
BSD, exactly as section 3 recorded, and is commercially usable. Its
`include/dionysus/zigzag-cone.h` is 121 lines and its reducer is Boost-free
(`ordinary-persistence.h`, `reduced-matrix.h/.hpp`, `reduction.h`, `chain.h`,
`chain.hpp`, `fields/z2.h` — 937 lines together, no Boost include among them).
Section 3 was right that the vendoring surface is small. It was wrong about
what that surface would attach to.

Three findings decided it:

1. **`zigzag-cone.h` is written over vertex sets; our zigzag is not.** It
   builds cone cells with `Cell::join(w)`, tests membership with
   `contains(w)`, and resolves which *copy* of a face a boundary refers to
   through `LinkedMultiFiltration::index(cell, i)`, a lookup in a
   `boost::multi_index_container` keyed by the cell's vertex set. This
   package's zigzag contract is arbitrary integer cell ids with explicit
   boundaries and no vertex sets anywhere (section 1, "What it accepts").
   Instantiating the header against our types means writing adapter types
   whose `join` and `contains` are fictions over a copy index — more code than
   the conversion is, and code that lies about what it represents. Meanwhile
   the copy lookup that its Boost container performs is information we already
   have for free: we learn which copy of a face is live at an insertion by
   walking the operation sequence, which we have to do anyway to make the
   filtration non-repetitive.
2. **Its reducer is the part we most wanted to change.**
   `ordinary-persistence.h` carries `// TODO: add clearing optimization`, and
   its `FastPersistence` alias has the clearing visitor commented out with
   `// FIXME`. By 5.1's own argument the whole practical win behind this
   conversion is that standard-persistence optimisations become available;
   vendoring a reducer without clearing would have imported the constraint we
   were trying to escape.
3. **Foreign code carried.** The vendoring route is ~1058 lines of someone
   else's headers plus adapters; the implemented route is ~400 lines of ours
   that fit the input contract exactly and that the differential harness can
   hold to account line for line.

So: `archive/cpp:test/native/zigzag_fast.hpp`, written from the paper (Dey–Hou,
arXiv:2204.11080, CC BY 4.0), after reading Dionysus 2's `zigzag-cone.h`
(BSD-3) as prior art; the read-back follows its value convention, and no code
is copied from it. FZZ's source was not read, no FZZ code is used, and FZZ
remains unusable — see section 2, unchanged, and `THIRD_PARTY_LICENSES.md`.

Section 3's own correction still binds and was honoured: Ripser cannot reduce
a converted filtration, and the conversion produces a Delta-complex a simplex
tree cannot hold, so this path carries its own boundary-matrix reducer. It is
120 lines, in the same header, and uses the Chen-Kerber twist.

### 5.3 What was built

| Layer | Index path | Filtered path |
| --- | --- | --- |
| TypeScript | `computeZigzagPersistenceFast` | `computeFilteredZigzagPersistenceFast` |
| Validation | `validateZigzagOperations` (shared) | same |
| Marshalling | `callZigzagBridge` (shared with the GUDHI path) | same |
| Embind | `computeZigzagPersistenceFastFromFlat` | `computeFilteredZigzagPersistenceFastFromFlat` |
| C++ | `computeZigzagPersistenceFast` | `computeFilteredZigzagPersistenceFast` |
| Backend | `tda_zigzag_fast::compute` (`archive/cpp:test/native/zigzag_fast.hpp`) | same, then values applied |

Same input contract as the shipped pair — arbitrary integer ids, unsorted
boundaries, re-insertion of a removed id, any valid interleaving — and the same
output shape. The two TypeScript entry points share one marshalling helper with
the shipped ones, so validation and cleanup cannot drift apart.

Four steps, all in the header:

1. **Non-repetitive.** Walk the operations; every spell of a cell id becomes a
   distinct *copy* with a birth operation, a death operation (or none) and a
   boundary naming the copies of its faces that were live at its birth. This is
   the paper's step 1, and it is the step the `updown` fixture exists to break:
   that fixture removes a whole upper layer and puts it back three or five
   times under the same ids.
2. **Cone.** One ordinary filtration of 1 + 2M cells over an apex w: the apex,
   then the M base copies in increasing birth, then the M cone cells w*c in
   *decreasing* death. Boundaries are `d(c)` unchanged for a base copy, and
   `c + w` (dimension 0) or `c + sum of w*t over the faces t of c` for a cone
   cell. The header proves this ordering is a valid filtration order in three
   lines, and the argument turns on deaths being distinct operation indices.
3. **Reduce over Z/2**, by decreasing dimension with clearing.
4. **Read back.**

### 5.4 The read-back rule

Give each cell of the cone filtration a *value*: a base copy carries the
operation index at which it was inserted, a cone cell w*c carries the operation
index at which c was removed (+infinity if it never was), and the apex carries
-infinity. Values are therefore operation indices into the caller's own array,
which is the output convention already.

For a persistence pair (i, j) of the reduced matrix with i the creator:

```
birth = min(v(i), v(j))
death = max(v(i), v(j))
dim   = dim(cell i)      if v(i) <= v(j)
        dim(cell i) - 1  otherwise
discard the pair if birth is +infinity
```

That one rule is the four interval types of the paper. Both cells in the base
block gives an ordinary pair, a class born by an insertion and killed by an
insertion (closed-open). Base cell paired with cone cell, base value smaller,
gives an extended pair: born by an insertion, killed by a *removal*
(closed-closed). The same pair the other way round — base value larger — is a
class born by a removal and killed by an insertion, one dimension down, because
removing a p-cell creates a (p-1)-class and inserting a p-cell kills one
(open-open). Both cells in the cone block is a relative pair: born by a removal,
killed by a removal, again one dimension down (open-closed).

Two details make the rule exact rather than approximately right, and both are
where an off-by-one would otherwise hide:

- **Ties cannot happen except at infinity.** A base value is the index of an
  insertion and a finite cone value is the index of a removal, and one
  operation is one or the other, so two finite values are never equal. That is
  why the rule needs no tie-break, and why zero-length bars cannot arise in the
  index form.
- **The discarded pairs are exactly the relative pairs among cells that are
  never removed.** Both their values are +infinity; they carry no zigzag
  interval. On an insert-only filtration they are the whole cone block, and
  dropping them is what makes the fast path reproduce `computePersistence`.

`death == +infinity` becomes `death_index = -1`, an essential bar, as in the
shipped path. The filtered form maps both endpoints through the caller's
filtration values afterwards, swaps them if a decreasing filtration inverts
them, and drops a bar unless `death - birth > 0` — GUDHI's own
`get_persistence_diagram(0., true)` convention, so the two filtered paths agree
bar for bar including which zero-length bars vanish.

### 5.5 Is it right?

`test/zigzag_differential.test.mjs` now carries two index backends and two
filtered backends, and **every one of its 33 assertions runs against all of
them**. Section 4 asked for exactly this and named the better of the two
options: the Betti-number oracle, the boundary-reversal test, the
`computePersistence` comparison and both GUDHI documentation examples were
pinned to `BACKENDS[0]` and now loop. So the fast path is held to

- bar-for-bar equality with the shipped backend on all ten fixtures, in the
  index form, with `same()` comparing sorted lists element by element so
  multiplicity counts;
- alive-bar counts equal to Z/2 Betti numbers computed by boundary-matrix rank
  with no persistence code involved, at 24+ sampled operations per fixture;
- equality with `computePersistence` (GUDHI persistent cohomology, a third
  algorithm) on the insert-only fixtures;
- invariance under reversing the ids inside every boundary;
- the documented bars of both GUDHI documentation examples.

**33 of 33 pass. There is no tolerance anywhere and no fixture was excluded.**

The native `archive/cpp:test/native/test_zigzag_fast.cpp` (on the branch `archive/cpp` since
2026-10-16; its checks are in `rust/tda-core/tests/zigzag.rs` on main) added
10 native tests under ASan and UBSan that do not go through WASM at all: GUDHI's documented example, one
micro-filtration per interval type of 5.4 so a regression in a single branch
names itself, a Z/2 Betti oracle checked at *every* operation of ten random
zigzag filtrations, boundary-order invariance, and a cell id cycled in and out
four times.

### 5.6 What it costs

Same machine, same method, same fixtures as section 1, so the numbers are
comparable to that table line for line.

- **Machine:** Apple M2 Ultra, 128 GB, darwin 25.5.0, Node v24.4.0.
- **Build:** `dist/persistent_cohomology.wasm`, release, C++20, Emscripten
  4.0.15, GUDHI 3.11.0. 1,177,610 bytes, up 10,772 from 1,166,838 — the whole
  conversion, its reducer and two more embind entry points.
- **Run:** 2026-09-10, `node --expose-gc benchmarks/benchmark_zigzag.mjs`,
  2 warmup, median of 5, nothing else on the machine. Full results in
  `benchmarks/benchmark_results_zigzag.json`.
- **Bar counts are identical on all 19 cases**, in both entry points. That is
  weaker evidence than the differential test (which compares the diagrams) but
  it is checked on the benchmark's much larger inputs, which the test does not
  reach.

| case | shape | simplices | ops | max resident | bars | GUDHI filtered (ms) | fast filtered (ms) | **speedup** | GUDHI index (ms) | fast index (ms) | fast µs/op |
| --- | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| noisy_circle_2d r=0.6 w=20 | window | 1109 | 1759 | 313 | 424 | 2.9 | 1.4 | **2.13x** | 3.0 | 1.7 | 0.78 |
| sphere_3d r=0.5 w=50 | window | 1309 | 2247 | 371 | 151 | 4.9 | 0.9 | **5.28x** | 5.4 | 1.6 | 0.42 |
| dense_ring_sparse_ring_3d r=0.4 w=80 | window | 18601 | 15180 | 1790 | 4507 | 39.9 | 19.6 | **2.04x** | 42.4 | 21.8 | 1.29 |
| circle n=200 r=0.3 w=40 | window | 9319 | 16467 | 1619 | 5499 | 41.2 | 51.7 | 0.80x | 44.3 | 52.1 | 3.14 |
| circle n=400 r=0.2 w=60 | window | 32891 | 60266 | 4426 | 22592 | 221.8 | 423.9 | 0.52x | 234.4 | 436.7 | 7.03 |
| circle n=800 r=0.1 w=80 | window | 63872 | 120696 | 6131 | 44167 | 546.6 | 636.0 | 0.86x | 536.5 | 645.7 | 5.27 |
| circle n=400 r=0.3 w=120 | window | 73797 | 123271 | 20160 | 56928 | 835.7 | 2409.1 | **0.35x** | 837.8 | 2327.0 | 19.54 |
| circle n=1600 r=0.05 w=100 | window | 106789 | 206174 | 6710 | 71537 | 1107.3 | 908.6 | 1.22x | 1147.2 | 973.6 | 4.41 |
| circle n=800 r=0.15 w=200 | window | 144659 | 250977 | 34435 | 113162 | 2010.5 | 7629.2 | **0.26x** | 2095.0 | 7584.8 | 30.40 |
| circle n=1600 r=0.08 w=160 | window | 311853 | 589528 | 30137 | 248332 | 6824.3 | 39222.8 | **0.17x** | 7484.5 | 38461.9 | 66.53 |
| circle n=200 r=0.3 lo=0.2 x3 | updown | 9319 | 34674 | 9319 | 13291 | 57.1 | 23.5 | **2.43x** | 61.8 | 27.1 | 0.68 |
| dense_ring_sparse_ring_3d r=0.4 lo=0.3 x3 | updown | 18601 | 59536 | 18601 | 26646 | 115.7 | 51.8 | **2.23x** | 115.0 | 54.0 | 0.87 |
| circle n=400 r=0.2 lo=0.15 x3 | updown | 32891 | 103891 | 32891 | 46397 | 233.3 | 84.1 | **2.77x** | 232.1 | 99.6 | 0.81 |
| circle n=800 r=0.1 lo=0.05 x5 | updown | 63872 | 508202 | 63872 | 198915 | 1017.2 | 373.7 | **2.72x** | 1079.2 | 415.0 | 0.74 |
| circle n=800 r=0.15 lo=0.1 x3 | updown | 144659 | 548594 | 144659 | 256195 | 1460.8 | 521.3 | **2.80x** | 1517.5 | 547.5 | 0.95 |
| circle n=200 r=0.3 | insert | 9319 | 9319 | 9319 | 5904 | 25.6 | 9.3 | **2.75x** | 24.7 | 9.6 | 1.00 |
| circle n=400 r=0.2 | insert | 32891 | 32891 | 32891 | 23527 | 103.6 | 37.9 | **2.73x** | 105.2 | 39.9 | 1.15 |
| circle n=800 r=0.1 | insert | 63872 | 63872 | 63872 | 45576 | 207.9 | 77.8 | **2.67x** | 215.3 | 81.4 | 1.22 |
| circle n=800 r=0.15 | insert | 144659 | 144659 | 144659 | 116075 | 681.4 | 219.5 | **3.10x** | 663.7 | 222.3 | 1.52 |

**The answer is not one number, and it is not the one section 3 predicted.**

- **`updown` (repetitive): 2.23x to 2.80x, flat across sizes**, all the way to
  548,594 operations. This is the shape section 3 flagged as the one a naive
  conversion gets *wrong*, and it is where the conversion is most reliably
  right and fastest. Cost per operation is 0.68-0.95 µs against the shipped
  path's 1.61-2.75, and it does not degrade with scale.
- **`insert` (insert-only): 2.67x to 3.10x**, also flat. Worth putting next to
  the third column of section 1: on the 144,659-simplex case the conversion
  takes **219.5 ms against `computePersistence`'s 275.1 ms** on the same
  filtration. The conversion path, which reduces a filtration of 289,319 cells
  — twice the input — beats GUDHI's persistent cohomology plus simplex-tree
  construction on the original 144,659. That is the reducer, not the
  conversion, and it is the one unambiguous win here.
- **`window` (sliding window): anywhere from 5.28x faster to 5.8x SLOWER, and
  the large cases are the slow ones.** It wins on the three small cases and on
  the sparse `circle n=1600 r=0.05` (1.22x); it loses on every case with a
  large resident complex, worst at 0.17x — 39.2 seconds against 6.8. Section 3
  estimated 1.0-2.0 seconds for exactly that case. The estimate was wrong by a
  factor of 20 to 40, and section 5.7 says why.

Section 3's predicted "3x to 7x" is therefore right in kind for two shapes out
of three and badly wrong for the third. The one honest summary sentence is:
**the conversion is 2.2x-3.1x faster whenever the order in which cells are
removed mirrors the order in which they were inserted, and slower — sometimes
much slower — when it does not.**

### 5.7 Where the time goes, measured

The `window` regression is not a mystery and was not left as one. A native
instrumented build (`archive/cpp:test/native/zigzag_fast.hpp` compiled outside WASM with
per-dimension counters, on filtrations regenerated natively to match
`test/fixtures/zigzag_filtrations.mjs`) puts **essentially all of the time in
one place: the top-dimensional block of the cone**, the columns of the cells
w*sigma for the 2-simplices sigma.

| case | shape | max resident | top-dim columns | column additions | **additions per column** | top-dim ms |
| --- | --- | ---: | ---: | ---: | ---: | ---: |
| circle n=800 r=0.15 | insert | 144659 | 129,127 | 1,141,849 | **8.8** | 82.9 |
| circle n=1600 r=0.05 w=100 | window | 6710 | 87,292 | 6,462,085 | **74** | 300.4 |
| circle n=800 r=0.1 w=80 | window | 6131 | 52,874 | 7,115,901 | **135** | 347.9 |
| circle n=400 r=0.2 w=60 | window | 4426 | 27,002 | 7,506,969 | **278** | 557.4 |
| circle n=800 r=0.15 w=200 | window | 34435 | 126,909 | 89,059,895 | **702** | 6096.0 |
| circle n=400 r=0.3 w=120 | window | 20160 | 63,802 | 78,335,865 | **1228** | 6825.4 |

Three things this rules out, each of which would have suggested a different
fix:

1. **It is not fill-in.** The longest working column ever seen is 100 entries
   on a 600,000-cell filtration. Columns stay sparse; a denser column
   representation (bit trees, PHAT-style heaps) has nothing to buy back. Cost
   is 2.1 ns per entry touched, which is close to what a sorted merge can do.
2. **It is not the clearing pass failing.** Clearing removes 126,909 of the
   141,456 codimension-one columns on the largest window case — it works. But
   the top dimension is where all the work is, and no clearing scheme can help
   there, because there is no dimension above it to clear from.
3. **It is not the conversion, the marshalling or the read-back.** Dimensions
   1 and 2 together take under 2 ms on cases where dimension 3 takes 6 seconds.

What it *is*: on the `window` shape each top-dimensional column needs tens to
thousands of reduction steps where the insert-only shape needs nine. The
structural reason — offered as a hypothesis, not a measurement — is that the
cone block is ordered by *removal* time while the base block is ordered by
*insertion* time. For `insert` the two coincide (nothing is removed, so the
cone block is ordered by dimension alone) and for `updown` they are exact
reverses of each other (the radius comes back down through the same cells in
the same order). For a sliding window they are neither: a cell is removed
w steps after it was inserted, so the two orders are offset by the window, and
the reduction walks that offset column by column.

**The untried experiment, named so it is not re-derived:** reduce the cone
filtration by *cohomology* — standard reduction of the anti-transposed matrix
— rather than by homology. That is the reason GUDHI's `computePersistence`
and Ripser are fast on complexes of this size and shape, it needs no new
dependency, and the transpose of a boundary matrix this sparse is cheap to
build. It is roughly a hundred lines on top of what is here. Whether the
number of reduction steps actually falls in the dual is not knowable from
these measurements and should be measured, not assumed. Do not start it
without also re-running section 5.5's harness, which is what makes such an
experiment safe.

### 5.8 Memory

Measured the way section 1 measures it, and for the same reason: this build
exports neither `HEAPU8` nor `wasmMemory`, so the benchmark's `heap_mb` column
still carries no signal. `benchmarks/benchmark_zigzag_memory.mjs` reports
process RSS growth across the single `computeFilteredZigzagPersistence*` call,
one case and one backend per process, `--expose-gc`. Single cold samples,
allocator-dependent, an upper bound; enough to say memory is not what decides
this, not enough to budget with. The `ms` column of that script is a cold first
call with no warmup and is *not* the benchmark figure.

| case | shape | ops | GUDHI RSS growth | fast RSS growth |
| --- | --- | ---: | ---: | ---: |
| circle n=1600 r=0.08 w=160 | window | 589,528 | +51.1 MB | **+140.7 MB** |
| circle n=800 r=0.15 w=200 | window | 250,977 | +58.6 MB | +49.0 MB |
| circle n=800 r=0.1 w=80 | window | 120,696 | +41.8 MB | +39.9 MB |
| circle n=800 r=0.1 lo=0.05 x5 | updown | 508,202 | +166.8 MB | +168.8 MB |
| circle n=800 r=0.15 | insert | 144,659 | +112.5 MB | **+67.9 MB** |

Comparable on four of five: within 5% on the two mid-size windows and on the
half-million-operation `updown`, and 40% *lower* on insert-only. The exception
is the largest window case, where the conversion holds 2.8x more — the same
case that is 5.8x slower, and for the same reason: it is doing far more
reduction work and holding the reduced columns of the dimension it is in. The
reducer already frees each dimension's columns when that dimension is done, so
peak memory is one dimension of the cone filtration, not all of it.

### 5.9 Recommendation

**Keep it, opt-in, not the default. Do not delete it, and do not switch
`computeZigzagPersistence` to it.**

- **Not the default,** because making it the default would turn the largest
  `window` case from a 6.8-second call into a 39-second one. Section 1 already
  identified large sliding windows as the shape where the shipped path is
  worst; a default that makes the worst case six times worse is not a default,
  whatever it does to the average.
- **Not deleted,** because on `updown` and `insert` it is 2.2x-3.1x faster with
  no exceptions and no size dependence, and on insert-only it beats
  `computePersistence` itself. It carries no dependency, no licence obligation
  and 10,772 bytes of `.wasm`, and it is pinned bar-for-bar against the shipped
  backend by 33 differential assertions plus 10 native ones. The maintenance
  cost of a second backend is real, and this is the cheapest form it can take.
- **The rule for a caller**, stated so it does not have to be re-derived:
  reach for `*Fast` when cells are removed in roughly the reverse of the order
  they were inserted (an oscillating parameter, a filtration that grows and
  shrinks back through the same cells) or when nothing is removed at all; stay
  on the default for a sliding window over a complex whose resident size runs
  into the tens of thousands. When in doubt, measure — both entry points take
  the same input and return the same bars, so switching is one identifier.

What would change this:

- **The cohomology experiment of 5.7 succeeds.** If reducing the anti-transpose
  drops the `window` cases to parity or better, the fast path becomes the
  default and the shipped GUDHI path becomes the fallback. That is the single
  highest-value follow-up on this page and it is bounded work.
- **A shipped feature needs representative cycles.** The conversion pairs cells
  of the cone, not of the input, so representatives need the apex machinery of
  arXiv:2502.17704 and are not available on this path. The shipped path does
  not offer them either, so this is a reason to build neither rather than to
  prefer one.
- **A shipped feature needs a coefficient field other than Z/2.** Neither path
  helps; section 3's note stands unchanged.

---

## 6. One engine, 2026-10-05

GUDHI left the module on 2026-10-05 (feat/no-gudhi; docs/DEVELOPMENT_HISTORY.md). Its
zigzag classes were the last GUDHI component, so the question of §5.9 —
which backend is the default — was decided by removing the other one, and
that was only acceptable if the conversion stopped losing on the shape where
§5.6 measured it 5.8x slower.

### What changed

- **The reduction.** The cone filtration of §5.3 is reduced by the
  cohomology reduction of `archive/cpp:test/native/twist_persistence.hpp` (Ripser's order,
  clearing; de Silva, Morozov and Vejdemo-Johansson for why its pairs are the
  homology pairs) instead of the homology reduction with the twist that §5.7
  measured spending its time in the top-dimensional block. This is the
  experiment §5.7 named and left untried. A `ConeView` presents the cone to the
  reducer (the value of a cell is its position, so the index filtration is
  the cone's order) and the pairs come back with their cells, which the
  read-back rule of §5.4 needs. The commutative-ladder engine's port of the
  same conversion (`ladder/tda-ladder/src/zigzag.rs`, Rust, GF(p)) already
  reduced by cohomology with clearing; the main module now does the same in
  C++. That port is not linked into the main module: it computes one homology
  dimension per call over its own cell-complex type, and it lives in the
  separate `dist/ladder` binary.
- **One engine.** On 2026-10-05 the index and the filtered method both ran
  it, and the `*Fast` twins and their raw exports were removed. Since 0.3.0
  one function, `zigzagPersistence`, returns the index pairs and, when every
  operation has a value, the value pairs, from one reduction: the internal
  export `zigzagPersistenceFlat(records, withValues)` takes the records as a
  `Float64Array` and returns `{ indices, values? }`, each a `Float64Array`
  `[dimension, birth, death] * m` (`-1` for the death index of a class alive
  after the last operation, which `zigzagPersistence` turns into `Infinity`).
- **The input contract is checked**, closing the "invalid input past the
  validator" gap of §1: an operation inserting a cell with a face that is not
  in the complex, a cell already in it, a vertex with faces, an edge without
  two faces, a face of the wrong dimension or listed twice, or removing a cell
  that is absent or still has a coface, is refused with a `RangeError` naming
  the operation (`rust/tda-core/tests/zigzag.rs`, `refusals`; first the native
  `archive/cpp:test/native/test_zigzag_fast.cpp`, `r_contract_refusals`).
  When the operations have values, values that are not monotone or are NaN
  are refused, and so is a list in which some operations have a value and
  others not; GUDHI's conventions are kept otherwise (values copied through,
  endpoints swapped on non-increasing values, bars of length zero dropped).
  An empty list is a `RangeError`; an argument of the wrong type (`ops[i].cell`
  not an integer, a boundary that is not an array) a `TypeError` or
  `RangeError` naming it.

### Is it right?

The same checks as §5.5, now against recordings of the engine that is gone:
`test/no_gudhi.test.mjs` compares the index and filtered barcodes of nine
zigzags (removals, re-insertions, ties, the documentation examples) with the
barcodes recorded from GUDHI's engine before the change;
`test/zigzag_differential.test.mjs` (33 assertions: the Betti oracle at
sampled operations, insert-only against `persistence`, reversed
boundaries), `test/python_zigzag.test.mjs` (24 Dionysus 2 sequences with true
removals) and `test/zigzag_ground_truth.test.mjs` (GUDHI's documentation
examples) all pass. On the 19 filtrations below, of up to 589,528 operations,
the two builds return the same barcodes, all 76 of them (index and filtered,
GUDHI's engine and the old `*Fast` path against the new engine; digests of the
sorted bars).

### What it costs

Same machine as §5.6 (Apple M2 Ultra, Node v24.4.0), the 19 filtrations of
`benchmarks/benchmark_zigzag.mjs`, timed through the public methods by
`benchmarks/no_gudhi/zigzag_time_build.mjs` on the build before the change
(integrate/engine-2026-10 at f99fed34, 1,699,409 bytes,
`benchmarks/no_gudhi/zigzag-integrated.json`) and on this one
(`zigzag-no-gudhi.json`, 1,577,501 bytes); one fresh module per case, median of 5 after a warmup (of 3
without one for calls over 3 s). Rendered by
`benchmarks/no_gudhi/zigzag_table.mjs`.

| case | shape | ops | bars | GUDHI filtered (ms) | old `*Fast` filtered (ms) | **now filtered (ms)** | vs GUDHI | vs old `*Fast` | GUDHI index (ms) | now index (ms) | vs GUDHI |
| --- | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| noisy_circle_2d r=0.6 w=20 | window | 1,759 | 424 | 3.1 | 1.4 | **0.9** | 3.49x | 1.54x | 3.2 | 0.6 | 5.37x |
| sphere_3d r=0.5 w=50 | window | 2,247 | 151 | 5.0 | 0.9 | **0.8** | 6.23x | 1.17x | 5.5 | 0.6 | 8.76x |
| dense_ring_sparse_ring_3d r=0.4 w=80 | window | 15,180 | 4,507 | 41.6 | 19.2 | **8.0** | 5.19x | 2.40x | 44.5 | 8.0 | 5.59x |
| circle n=200 r=0.3 w=40 | window | 16,467 | 5,499 | 38.8 | 49.5 | **4.3** | 9.03x | 11.50x | 41.7 | 4.5 | 9.28x |
| circle n=400 r=0.2 w=60 | window | 60,266 | 22,592 | 235 | 430 | **18.5** | 12.74x | 23.27x | 235 | 18.1 | 12.97x |
| circle n=800 r=0.1 w=80 | window | 120,696 | 44,167 | 553 | 846 | **51.8** | 10.67x | 16.33x | 556 | 50.7 | 10.98x |
| circle n=400 r=0.3 w=120 | window | 123,271 | 56,928 | 859 | 3,386 | **51.6** | 16.64x | 65.62x | 844 | 50.8 | 16.62x |
| circle n=1600 r=0.05 w=100 | window | 206,174 | 71,537 | 1,221 | 1,223 | **143** | 8.57x | 8.58x | 1,213 | 144 | 8.45x |
| circle n=800 r=0.15 w=200 | window | 250,977 | 113,162 | 2,088 | 11,176 | **130** | 16.05x | 85.89x | 2,118 | 129 | 16.44x |
| circle n=1600 r=0.08 w=160 | window | 589,528 | 248,332 | 7,231 | 56,445 | **785** | 9.21x | 71.88x | 7,364 | 769 | 9.57x |
| circle n=200 r=0.3 lo=0.2 x3 | updown | 34,674 | 13,291 | 72.2 | 33.1 | **9.2** | 7.83x | 3.59x | 69.7 | 9.0 | 7.76x |
| dense_ring_sparse_ring_3d r=0.4 lo=0.3 x3 | updown | 59,536 | 26,646 | 132 | 64.8 | **17.9** | 7.38x | 3.62x | 143 | 15.5 | 9.20x |
| circle n=400 r=0.2 lo=0.15 x3 | updown | 103,891 | 46,397 | 272 | 118 | **29.4** | 9.25x | 4.02x | 279 | 26.2 | 10.67x |
| circle n=800 r=0.1 lo=0.05 x5 | updown | 508,202 | 198,915 | 1,237 | 530 | **124** | 9.99x | 4.28x | 1,207 | 135 | 8.96x |
| circle n=800 r=0.15 lo=0.1 x3 | updown | 548,594 | 256,195 | 1,768 | 728 | **149** | 11.85x | 4.88x | 1,896 | 153 | 12.39x |
| circle n=200 r=0.3 | insert | 9,319 | 5,904 | 26.5 | 12.8 | **4.1** | 6.41x | 3.10x | 25.9 | 3.5 | 7.47x |
| circle n=400 r=0.2 | insert | 32,891 | 23,527 | 115 | 53.9 | **14.6** | 7.86x | 3.68x | 118 | 12.8 | 9.25x |
| circle n=800 r=0.1 | insert | 63,872 | 45,576 | 237 | 102 | **24.9** | 9.52x | 4.09x | 239 | 25.4 | 9.38x |
| circle n=800 r=0.15 | insert | 144,659 | 116,075 | 712 | 290 | **63.4** | 11.24x | 4.58x | 719 | 62.3 | 11.55x |

- **Faster than GUDHI's engine on every case:** 3.5x to 16.6x on the filtered
  method and 5.4x to 16.6x on the index method, at every size up to 589,528
  operations (7.2 s to 0.79 s on the largest).
- **Faster than the old `*Fast` path on every case,** including the
  sliding windows where §5.6 measured it up to 5.8x slower than GUDHI: the
  worst of those (39.2 s in §5.6, 56.4 s in this run on the build before the
  change) takes 0.79 s now. The cohomology reduction is
  what removed the regression; §5.7's diagnosis (reduction steps in the top
  block, not fill-in) was right, and the dual does not pay them.
- Per operation the cost now ranges from 0.24 to 1.33 µs (filtered), against
  the 1.61 to 12.21 µs of §1.

Not measured here: memory (§5.8's method), and shapes other than these three.
Quote the shape and the size with a number, as §5 asks.

---

## Sources

Licence facts were read from primary sources on 2026-09-09; each is the
project's own repository file or its own documentation, not a third-party
summary.

| Claim | Source |
| --- | --- |
| GUDHI zigzag is MIT, no CGAL | `gudhi/zigzag_persistence.h` and `gudhi/filtered_zigzag_persistence.h` header banners; https://gudhi.inria.fr/doc/latest/index.html package list ("Copyright: MIT"); https://gudhi.inria.fr/licensing/ on the "(GPL v3)" marker |
| The shipped algorithm | https://gudhi.inria.fr/doc/latest/citelist.html ref. [41]; `biblio/bibliography.bib` key `zigzag` |
| "suited for smaller filtrations" | `gudhi/filtered_zigzag_persistence.h`, class doc of `Filtered_zigzag_persistence_with_storage` |
| Zero-length bars dropped | `gudhi/filtered_zigzag_persistence.h`, `_get_persistence_diagram`: `death - birth > shortestInterval` |
| Z/2 only | `gudhi/zigzag_persistence.h`, TODO above `Zigzag_persistence` |
| FZZ has no licence file, academic use only | https://github.com/taohou01/fzz (no `LICENSE`; GitHub licence API returns `null`), README "License" section; mirror https://github.com/TDA-Jyamiti/fzz identical |
| FastZigzag paper is CC BY 4.0 | https://drops.dagstuhl.de/entities/document/10.4230/LIPIcs.ESA.2022.43; arXiv:2204.11080 |
| Non-repetitive, and the four conversion steps | arXiv:2204.11080v2, abstract and §§2–3 |
| HomCloud is GPL-3.0-or-later | https://homcloud.dev/LICENSE; https://homcloud.dev/index.en.html |
| RuCPD is GPL-3.0-or-later and submodules FZZ | https://bitbucket.org/tda-homcloud/rucpd/raw/main/LICENSE; its `.gitmodules` (`external_projects/fzz` → `TDA-Jyamiti/fzz`) |
| giotto-ph is AGPL-3.0 | https://raw.githubusercontent.com/giotto-ai/giotto-ph/main/LICENSE; README; `setup.py` |
| Dionysus 2 is modified BSD | https://raw.githubusercontent.com/mrzv/dionysus/master/LICENSE.txt; `LEGAL.txt`; https://mrzv.org/software/dionysus2/ ("Modified BSD license") |
| Dionysus 2 has the fast-zigzag / apex path | `include/dionysus/zigzag-cone.h`; https://mrzv.org/software/dionysus2/tutorial/fast-zigzag-apex.html; arXiv:2502.17704 |
| Ripser is MIT | `third_party/ripser/COPYING.txt` while it was vendored (removed 2026-10-05); `docs/RIPS_REPRESENTATIVES.md` |

Related documents in this repository: `SPEC.md` (NFR-1, the permissive-linking
rule), `THIRD_PARTY_LICENSES.md` (what is vendored and what is only ever run
out of tree), `WASM_HONESTY.md`, `docs/RIPS_REPRESENTATIVES.md`.
