# Zigzag persistence: what we ship, and what we cannot

Decision record. It answers three questions and closes one of them: what the
zigzag path in this package does and costs, why the fastest published
implementation cannot be used here, and what a faster licence-safe path would
cost to build.

Every timing below was measured on this machine and this build. Nothing is
copied from a paper's own tables.

---

## 1. What we ship today

### The path

Two entry points, one backend.

| Layer | Index path | Filtered path |
| --- | --- | --- |
| TypeScript | `computeZigzagPersistence` (`src/persistent_cohomology.ts:2670`) | `computeFilteredZigzagPersistence` (`src/persistent_cohomology.ts:2741`) |
| Validation | `validateZigzagOperations` (`src/types.ts:569`) | same |
| Marshalling | `operationsToFlat` (`src/types.ts:550`) into an embind `VectorDouble` | same |
| Embind | `computeZigzagPersistenceFromFlat` (`src/persistent_cohomology.cpp:2430`) | `computeFilteredZigzagPersistenceFromFlat` (`src/persistent_cohomology.cpp:2482`) |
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
packages. Ripser is MIT and already vendored (`docs/RIPSER.md`). And Dionysus 2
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
(`computeRipsPersistenceRipser`, `computeRipsPersistenceRipserFromDistanceMatrix`),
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
grant-back paragraph — the same shape of clause already accepted here for Hera
and for Ripser. `LEGAL.txt` adds the standard US Department of Energy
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

`test/zigzag_differential.test.mjs` is written to take a second backend. It has
one today, so it currently compares the shipped backend against its other entry
point and against independent invariants. Pointing it at a second backend is
three lines; making the comparison mean something is the rest of this section.

### Wiring

In the `before()` hook:

```js
BACKENDS.push({ name: 'gudhi-zigzag (index path)', run: (ops) => g.computeZigzagPersistence(ops).bars });
BACKENDS.push({ name: '<new backend>',            run: (ops) => g.computeZigzagNew(ops).bars });
```

`run` takes the `ZigzagOperation[]` and returns an array of bars in the **index
form**: objects with `dimension`, `birth_index` and `death_index`, the last
negative for an essential bar. Every case then runs for every backend, and
`same()` compares every pair.

### Which checks reach a second backend, and which do not

As written, only the first test loops over `BACKENDS`. The Betti-number oracle,
the boundary-reversal test and the `computePersistence` comparison all use
`BACKENDS[0]`, and the filtered-entry-point comparisons use the shipped
`computeFilteredZigzagPersistence`. An implementer who appends a backend gets
pairwise agreement with the shipped one and nothing else.

That is deliberate but not sufficient. Do one of two things:

- put the new backend **first** in `BACKENDS`, so the oracles run against it
  and the shipped path becomes the comparison; or
- change `BACKENDS[0]` to a loop over `BACKENDS` in the Betti and reversal
  tests. This is the better change and it is small.

Pairwise agreement alone proves only that two implementations share their
mistakes.

### Conventions that must match

1. **Indices are operation indices.** Birth and death are positions in the
   input `ops` array, counting removals, from 0. Not cell ids, not step
   numbers, not "insertion number".
2. **Essential bars are reported, with a negative death index.** A backend that
   omits them fails the Betti check immediately: essential classes are alive.
3. **Zero-length bars are reported in the index form.** They are dropped only
   when mapping to filtration values (`valueForm`), and the harness does that
   itself.
4. **Multiplicity matters.** `same()` compares sorted lists element by element,
   so a repeated bar must be repeated.
5. **Boundary order is not input.** The reversal test requires it.
6. **Ids may repeat after removal**, and removals carry an empty boundary and
   `dimension: 0`.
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
backend built on it would inherit that (`docs/RIPSER.md`, "Ripser stores
filtrations as `float`") — does not meet the contract as written. It has two
honest options: return index-form bars only and let the harness map them to
values, or the contract gets a documented tolerance and this paragraph gets
rewritten. Silently relaxing `same()` to an epsilon comparison is the wrong
answer; it would also stop the harness from noticing an endpoint that is off by
one operation.

### Cost of running it

The ten fixtures are built from committed clouds through `computeRipsComplex`
and are small by design — the largest is the `sphere_3d` sliding window. The
whole file runs in a few seconds. Scale lives in
`benchmarks/benchmark_zigzag.mjs`, which shares the same generators
(`test/fixtures/zigzag_filtrations.mjs`), so a second backend is timed on
exactly the filtrations it is pinned on.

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
| Ripser is MIT | `third_party/ripser/COPYING.txt`; `docs/RIPSER.md` |

Related documents in this repository: `SPEC.md` (NFR-1, the permissive-linking
rule), `THIRD_PARTY_LICENSES.md` (what is vendored and what is only ever run
out of tree), `WASM_HONESTY.md`, `docs/RIPSER.md`.
