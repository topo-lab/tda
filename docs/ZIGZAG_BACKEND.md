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

PLACEHOLDER_MEASUREMENTS

---

## 2. Why the fastest published implementation is not available to us

PLACEHOLDER_LICENCES

---

## 3. The licence-safe options, ranked

PLACEHOLDER_OPTIONS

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
