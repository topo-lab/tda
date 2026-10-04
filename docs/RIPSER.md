# Ripser Vietoris–Rips persistence path

## Goal

The vendored Ripser gives Rips bars a **representative cycle**:
`computeRipsPersistenceRipserWithRepresentatives*` return the diagram plus,
for every finite pair in the requested dimensions, a chain to draw.

Until 2026-10-05 it also served pairs-only Rips persistence
(`computeRipsPersistenceRipser*`, float32). Those methods were removed when Rips
persistence was routed to the Rust core: `computeRipsPersistence*` return the
same diagram in double, with GUDHI's values. This copy of Ripser was switched to
`double` filtration values at the same time (`value_t`, a local change), so the
`pairs` of the representative path are `computeRipsPersistence`'s diagram,
value for value.

## Layout

| Piece | Role |
| --- | --- |
| `third_party/ripser/` | Vendored Ripser (`ripser.cpp` + MIT `COPYING.txt` + `CONTRIBUTING.txt`) |
| `third_party/ripser/ripser_lib.hpp` | Small `tda_ripser::` C++ API |
| `scripts/build_ph.sh` | Compiles `ripser.cpp` with `-DRIPSER_AS_LIB` into the WASM module |
| `computeRipsPersistenceRipserWithRepresentatives*` | Embind + TypeScript entry points: pairs plus representative cycles |

## API

```ts
gudhi.computeRipsPersistenceRipserWithRepresentatives(
  points,          // flat number[]
  dimension,       // ambient dim
  maxDim,          // homology up to this dimension (Ripser --dim)
  threshold?,      // diameter cutoff; Infinity => enclosing radius
  modulus?,        // prime in [2, 251], default 2
  representativeDims?   // default [0, 1, ..., maxDim]; [] for the diagram alone
): RipserRepresentativesResult

gudhi.computeRipsPersistenceRipserWithRepresentativesFromDistanceMatrix(
  distanceMatrix, numPoints, maxDim,
  threshold?, modulus?,
  representativeDims?
): RipserRepresentativesResult
```

## Semantics vs GUDHI Rips

- Filtration is Vietoris–Rips diameter (= max pairwise distance on a simplex),
  same combinatorial filtration as GUDHI `Rips_complex` edge-length expansion.
- This copy stores filtrations as `double` (upstream uses `float`): the values
  are the doubles GUDHI and `computeRipsPersistence` compute.
- Pair emission order is not part of the contract; sort before comparing.
- **Cofacets:** Ripser `maxDim = k` still reduces against (k+1)-cofacets
  internally. Matching GUDHI H1 therefore needs
  `computeRipsComplex(..., maxSimplexDimension >= 2)` before
  `computePersistence`.
- Coefficient field: Ripser modulus (prime); GUDHI path uses
  `computePersistence(..., coeffField)`.

## Representative cycles

The Explorer draws no cycle the engine did not return. Until now the Rips path
returned none, so a Rips bar was a number and nothing more.
`computeRipsPersistenceRipserWithRepresentatives*` closes that: alongside the
same diagram, it returns for every finite pair in the requested dimensions the
simplices of a representative **cycle** — for H1, the edges of a loop on the
cloud.

### Cocycle vs cycle, and which one this is

Ripser is a *co*homology algorithm. It reduces the coboundary matrix, walking
the filtration backwards, and what it holds in its working column at the moment
it finds a pair is a representative **cocycle** — an assignment of field
elements to simplices, i.e. a linear functional on chains. That object is
essentially free: it is already in memory, and upstream's
`representative-cocycles` branch does little more than print it. But it is not a
subset of the cloud. A cocycle for an H1 bar is supported on edges that *cut*
the loop rather than on edges that *form* it; there is no polygon in it to draw.
(It has real uses — cocycles are what circular-coordinate methods integrate —
but "highlight this loop on the point cloud" is not one of them.)

A representative **cycle** is the homology-side object: an actual chain whose
boundary is zero. Getting one means reducing the boundary matrix, which is
precisely the matrix Ripser's whole design exists to avoid touching. So we run
Ripser's cohomology pass first, unchanged, and then a second, homology-side
reduction over just the columns it paired — the death simplices of the finite
bars. The reduced column of a death simplex is a cycle whose largest simplex is
the birth simplex.

**What we gave up by choosing cycles:** the second reduction (see the cost table
below), essential bars (upstream's branch carries a `// TODO: essential indices
missing` and so does this port — an infinite bar gets no representative), and
cocycles themselves, which are not exposed at all. If a circular-coordinate or
cocycle-based consumer ever appears, that is a separate entry point over the
`representative-cocycles` branch, not a reshaping of this one.

### What the returned cycle guarantees

For each `RipserRepresentativeCycle`, checked on the fixtures in
`test/ripser_representatives.test.mjs`:

- **It is a cycle.** Its boundary vanishes over Z/`modulus`. For H1 over Z/2
  that is "every vertex has even degree in it"; in general every `(d-1)`-face is
  covered an even number of times (signed, for `modulus > 2`).
- **It exists at the birth.** Every simplex in it has diameter `<= birth`,
  compared exactly (filtration values are `double` in this copy; they were
  `float32` before 2026-10-05).
- **The birth is attained and is tight.** Some simplex has diameter exactly
  `birth`, and the part of the chain strictly below `birth` is no longer a
  cycle. Take the longest edge out of an H1 loop and you get a path: still
  connected, no longer a loop. So the class is not present before its birth.
- **The diagram does not move.** The `pairs` returned are, as a multiset and
  value for value, the pairs `computeRipsPersistence` (the Rust core) returns on
  the same input. Representatives are computed after Ripser's cohomology pass,
  not instead of it.

Geometry, on the committed fixtures: the noisy circle's one long H1 bar has
winding number ±1 about the cloud's centroid (it goes around); the dogbone's two
significant H1 bars are simple loops, neither of which winds around the other's
centre (different holes — the fixture is documented `H1 = 2`, two lobes and a
neck); the sphere's H2 bar is a closed surface of triangles.

### What "tight" does NOT guarantee

The reduction does not stop when it finds the pivot. It banks the pivot and
keeps reducing what is left of the column — upstream calls this *exhaustive
reduction*, and it is where the `tight-representative-cycles` branch gets its
name. It is a heuristic that tends to produce shorter cycles, and nothing more:

- **It is not the shortest cycle in its class.** Nothing here solves a
  minimization. A shorter homologous loop may exist and this will not find it.
- **It is not canonical.** Which cycle you get depends on the column order and
  on which columns happened to be available to reduce against. A different
  `threshold`, `maxDim` or `modulus` may hand back a different loop for the same
  bar. Only the four guarantees above are contractual.
- **It is not "the" loop of the hole.** Homology has a basis, not a canonical
  one: for a cloud with two holes, "loop around A", "loop around B" and "loop
  around both" are three cycles spanning a two-dimensional space, and any two of
  them are a legitimate answer. The dogbone shows this — the two bars you get
  are two of those three.

### Cost

`benchmarks/benchmark_ripser_representatives.mjs`, medians of 5 after 2 warmups,
release build, Node 24, Apple Silicon. `reps_ms` asks for every dimension,
`h1_ms` for `[1]` only:

| fixture | n | maxDim | threshold | finite pairs | pairs_ms | reps_ms | h1_ms | reps/pairs |
| --- | --- | --- | --- | --- | --- | --- | --- | --- |
| noisy_circle_2d | 60 | 1 | enclosing | 60 | 1.19 | 1.65 | 1.24 | 1.39x |
| ellipse_2d | 60 | 1 | enclosing | 61 | 0.56 | 0.86 | 0.76 | 1.54x |
| dogbone_2d | 66 | 1 | enclosing | 69 | 0.83 | 1.20 | 1.08 | 1.45x |
| sphere_3d | 150 | 1 | 0.7 | 253 | 1.40 | 3.80 | 3.28 | 2.71x |
| sphere_3d | 150 | 1 | enclosing | 253 | 7.56 | 11.07 | 10.41 | 1.46x |
| sphere_3d | 150 | 2 | 0.45 | 253 | 0.95 | 3.03 | 2.67 | 3.18x |
| sphere_3d | 150 | 2 | enclosing | 254 | 246.41 | 253.03 | 253.02 | 1.03x |
| dense_ring_sparse_ring_3d | 240 | 1 | enclosing | 272 | 16.83 | 19.71 | 19.64 | 1.17x |
| dense_ring_sparse_ring_3d | 240 | 2 | 0.6 | 271 | 28.55 | 30.63 | 29.48 | 1.07x |

So: **1.03x to 3.18x**, and the ratio is worst exactly where the barcode is
cheap. The added work scales with the number of finite pairs in the requested
dimensions, not with the size of the cloud, so on the runs that actually hurt
(the sphere's H2 at the enclosing radius, 246 ms) the overhead is 3%, while on
a 1 ms barcode with 104 H1 bars it is 3x of very little. Ask only for the
dimensions you will draw: `representativeDims` is that knob, and `[]` costs
nothing.

## License

Ripser is MIT with an extra enhancement-grant clause (`CONTRIBUTING.txt`).
Documented in `THIRD_PARTY_LICENSES.md` and `WASM_HONESTY.md`. Local library
facade changes are MIT and, by that clause, also licensed back to Ulrich Bauer
when published without a separate agreement.

Two upstream commits are vendored: master `01add51...` for the whole file, and
`tight-representative-cycles` `f545200...` for the representative-cycle delta,
back-ported by hand because that branch forked from a 2021 master and its diff
does not apply. Both pins and the full line-by-line delta are in
`third_party/ripser/README.md`.

## Library-embed fix

Upstream Ripser keeps `static` boundary/coboundary enumerators that
reference the current `ripser` instance. That is fine for the CLI
(one instance per process) but dangling across library calls. The
vendored copy makes those enumerators non-static.

## Deferred

- Apparent-pair / clearing tuning knobs beyond upstream defaults.
- Optional robin-hood hashmap (`USE_ROBINHOOD_HASHMAP`) — not vendored.
- Sparse triplet matrix input (Ripser CLI `sparse` format).
- Ratio filtering (`--ratio`); fixed at 1.0 (drop zero-persistence pairs only
  via Ripser's `death > birth * ratio` check).
- Separate WASM module split (still linked into `persistent_cohomology.wasm`).
- Representative COCYCLES (upstream `representative-cocycles`): not vendored.
  See "Representative cycles" above for why cycles were taken instead.
- Representatives for ESSENTIAL classes: upstream's branch carries a
  `// TODO: essential indices missing` and so does this port.

## What is checked

`test/ripser.test.mjs` covers the API and a four-point square.
`test/ripser_differential.test.mjs` compares the two paths' whole diagrams on
the committed fixtures — the noisy circle, the ellipse and the dogbone at
several thresholds, and the sphere in H1 and (subsampled) in H2 — plus the
distance-matrix entry point against the point-cloud one. It encodes the four
conventions above, so a change to any of them fails a test rather than silently
producing a different diagram. The comparison restricts to dimensions 0..maxDim:
at the (k+1)-cap GUDHI also reports H_(k+1) classes that cannot die for want of
(k+2)-simplices, and those are artifacts of the cap, not features.

`test/ripser_representatives.test.mjs` checks the representative-cycle contract
on the same fixtures, against the point cloud itself rather than against a
second implementation: the Z/2 (and Z/3, Z/5) cycle condition, every simplex
present at the birth, the birth attained and tight, the diagram unchanged from
the pairs-only path, and the geometry — winding numbers for the noisy circle
and the dogbone, closedness for the sphere's H2 surface.
