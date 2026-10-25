# Representatives of Rips bars

`ripsPersistence` with the `representatives` option returns a Vietoris–Rips
diagram and, for every pair of the dimensions you ask for, a chain that
stands for it: a **cycle** to draw, or a **cocycle**. Both come from the Rust
core (`rust/tda-core/src/rips/reps.rs`), inside the one wasm module. Until
2026-10-05 the cycles came from a vendored copy of Ripser
(`computeRipsPersistenceRipserWithRepresentatives*`, `third_party/ripser`);
that copy is gone, see "History" below.

## API

```ts
import * as tda from '@topolab/tda-wasm';
await tda.load();

const result = tda.ripsPersistence(
  points,   // a point cloud { coords: Float64Array, d } or a distance matrix { distances: Float64Array }
  {
    maxDim: 1,                // homology up to this dimension, 0..9; default 1
    maxEdgeLength: Infinity,  // diameter cutoff; Infinity (default) = enclosing radius
    coeff: 2,                 // prime from 2 to 2^31 − 1; default 2
    representatives: { kind: 'cycles', dims: [1] }  // or true for the defaults
  }
);
result.pairs                          // the diagram: pairs[k] = [birth, death, …] for H_k
result.representatives                // RipsRepresentatives
tda.materialize(result.representatives)  // RipsRepresentative[]
```

- `kind: 'cycles'` (default): one representative per **finite** pair.
  `kind: 'cocycles'`: one per pair, essential pairs included.
- `dims`: default `0..maxDim`; each entry must be an integer from 0 to
  `maxDim` (a `RangeError` otherwise); `[]` returns no representatives.
- `result.representatives` is typed arrays, `RipsRepresentatives`: `kind`;
  `dims`, `pairIndex`, `births` and `deaths`, one entry per representative:
  representative `i` stands for pair `pairIndex[i]` of dimension `dims[i]`,
  the pair `result.pairs[dims[i]][2 p]`, `result.pairs[dims[i]][2 p + 1]`
  with `p = pairIndex[i]` (its birth and death are also `births[i]` and
  `deaths[i]`); representatives come in the order of the pairs, by dimension,
  then by `pairIndex`. The simplices of representative `i` are `simplexOffsets[i] ..
  simplexOffsets[i+1]` (with `coefficients` at the same positions) and its
  vertex ids, `dims[i] + 1` per simplex, are
  `vertices[vertexOffsets[i] .. vertexOffsets[i+1]]` (`vertices` an
  Int32Array of point indices).
- `materialize(result.representatives)` builds the objects: a representative
  is `{ dim, pairIndex, birth, death, simplices, coefficients, vertices }`;
  `simplices` are vertex lists, ascending (a simplex is oriented by that
  order), in filtration order; `coefficients` are in `(-coeff/2, coeff/2]`
  (all 1 over Z/2); `vertices` are the distinct vertices touched.
- Until the integration of the flat API (integrate/engine-2026-10) the result
  was an object: the pairs as objects with their dimension,
  `pairsByDimension`, `essentialCount`, `representatives` materialized on
  first read, and the typed arrays as the non-enumerable `flatPairs` and
  `flatRepresentatives`. From then until 0.3.0 the typed-array result
  carried the diagram itself as `pairs`, flat `[dimension, birth, death] * m`,
  and `pairIndex` counted pairs across dimensions.

The diagram is the one `ripsPersistence` returns without `representatives`,
as a multiset in each dimension, every value bit (the order within a
dimension may differ). Distances are computed in double in
GUDHI's order; a distance matrix is read on its strict lower triangle,
`Infinity` entries being absent edges.

## Cycles and cocycles

The Rust core computes Rips persistence by cohomology (Bauer, "Ripser",
2021): coboundary columns of the `d`-simplices in decreasing filtration
order, clearing, apparent and emergent pairs, over a filtration refined by
edge rank. For a pair `(σ, τ)` — birth simplex `σ`, death simplex `τ` — that
reduction holds the column `V` of simplices whose coboundaries it added to
`δσ`: `σ` itself plus simplices later than `σ`. Its coboundary has no simplex
before `τ`.

- **A cocycle** is that column. It is a cocycle of the complex just before
  `τ` and vanishes on everything before `σ`; it is non-trivial at the birth
  and does not extend over the death. It is what ripser.py's `do_cocycles`
  returns, and what circular coordinates integrate. It costs a copy of the
  columns the reduction keeps anyway. For an essential class the coboundary
  reduces to zero, and the column is a cocycle of the whole complex. A
  cocycle is a function on simplices, not a
  subset of the cloud: an H1 cocycle sits on the edges that *cut* a loop.
- **A cycle** is the homology-side object, a chain with zero boundary: for H1
  the edges of a loop, for H2 the triangles of a closed surface. The pairs are
  the same in homology and cohomology (de Silva, Morozov, Vejdemo-Johansson,
  "Dualities in persistent (co)homology", 2011), so a second reduction over
  the boundary columns of the death simplices `τ` alone suffices, in
  increasing filtration order. The reduced column of `τ` is a cycle whose
  latest simplex is `σ` and which is the boundary of a chain whose latest
  simplex is `τ`.
  A low that belongs to an apparent pair (never a column of the cohomology
  pass) is cancelled with the boundary of its apparent cofacet. Past the
  pivot the reduction goes on and cancels every earlier low it can
  ("exhaustive reduction", the idea of Ripser's `tight-representative-cycles`
  branch): the cycle tends to move to early, short simplices. Essential
  classes get no cycle: one would need the reduction of the whole boundary
  matrix in its dimension.
- **H0**: the cycle of a finite bar is the boundary of the death edge, the
  0-cycle `[u] - [v]` on its two ends; the cocycle is the indicator of the
  component that edge merges into the other, as it was just before (union by
  size: the smaller one), and of the whole component for an essential class.

Both are computed on the **uncollapsed** filtration. `ripsPersistence`
without `representatives` collapses edges first where that pays (maxDim 2 and up, and long-lived
classes in dense filtrations): the collapsed complex has the same diagram but
other simplices, and its cocycles are not cocycles of the Rips complex. So on
such input the representative call does the reduction the collapse saves (the
150-point sphere below at maxDim 2: 65 ms against 39 ms).

**Memory.** Without the collapse, a long-lived class in a dense filtration
can fill a working column with tens of millions of entries. Working columns
are compacted (equal entries summed) as they grow and bounded at 256 MiB, the
columns one dimension stores at twice that; past the bound the call is
refused with an `Error` (`input too large: …`) instead of running the module
out of memory.
When only cycles are asked for in dimensions 1 and up, the refusal is not
final: the cycles are computed again on the collapsed filtration. Its
complexes are subcomplexes of the Rips complexes, homotopy equivalent through
the inclusions, so its cycles are cycles of the Rips complex and represent
the same bars (`rust/tda-core/src/rips/reps.rs` checks them against the
uncollapsed cocycles). A 2,000-point noisy circle at the enclosing radius:
cocycles refused after 0.5 s, cycles in 1.4 s through the collapse
(`ripsPersistence` without `representatives` 1.3 s); the removed Ripser path ran out of memory
there (`std::bad_alloc` after 6.3 s).

## What is checked

`test/rips_representatives.test.mjs` checks every representative of 80 inputs
(the fixtures of the former Ripser tests at their thresholds, the README
octagon, one and two points, collinear and duplicate points, lattices with
equal bars, 36 seeded clouds in 1 to 4 dimensions up to maxDim 3, 16
distance matrices (ties, zeros, absent edges, an asymmetric one, a Euclidean
one), a 200-point torus; fields 2, 3, 5, 7, 251, and 257 and 46337 on three more),
both kinds, against the input itself (`test/fixtures/rips_representatives/check.mjs`,
plain arithmetic, no engine code). For a bar `[b, d)` of dimension `k`, `K_t`
the simplices of diameter `<= t`, `K_<t` those below `t`:

| | cycle `z` | cocycle `f` |
|---|---|---|
| well-formed | `k + 1` distinct ascending vertices in range, no duplicate simplex, coefficients normalized and non-zero, every simplex in the complex (threshold, absent edges) | same |
| closed | `∂z = 0` over Z/p (H0: coefficients sum to 0) | `δf = 0` on every `(k+1)`-simplex of diameter `< d` (for an essential bar, inside the complex) |
| at the birth | every simplex has diameter `<= b`, one exactly `b` | every simplex has diameter in `[b, d]`, one exactly `b` |
| at the death | `z ∈ Z(K_<b) + B(K_d)` (linear algebra) | `δf ≠ 0` on some simplex of diameter exactly `d` |
| alive in between | `z ∉ Z(K_<b) + B(K_<d)` (linear algebra) | via the pairing below |

The linear algebra runs over Z/p after projecting away the simplices below
`b`, on every bar whose value range holds at most 200,000 `(k+1)`-simplices:
590 bars of dimension 1 and up, all but the sphere's H2 bar at 150 points. H0
is checked by a union-find sweep instead (components of `K_<d` and `K_d`).

The pairing ties the two kinds together. For the bars of one value `(b, d)`
(usually one bar; nine on a 4 x 4 lattice) the matrix `<f_i, z_j>` must be
invertible over Z/p. Since `f` vanishes on `Z(K_<b) + B(K_<d)` (it is zero
below `b` and closed below `d`), a non-zero pairing proves `z` is not in that
space, with multiplicity; since `z` is a cycle of `K_b` that is a boundary in
`K_d` up to `Z(K_<b)`, it proves `f` is not a coboundary at the birth plus a
cocycle of `K_d` restricted there: the cohomological statement that `f`
represents the bar.

Against the old build. `test/fixtures/rips_representatives/oracle.json` was
recorded first, from the build whose methods still ran the vendored Ripser
(feat/engine-routing at 07d79435), by `record.mjs`: every diagram, and the
check of every cycle that build returned. All 2,816 old cycles pass the same
checks (590 bars by linear algebra). The new diagrams equal the recorded
ones, every value bit, on all 79 inputs the old method accepted (it refused
one point), and equal those of `ripsPersistence` without `representatives`
on all 83.

Against ripser.py 0.6.15 (`ripser_py.json`, written by `ripser_py.py` from
the same distance matrices; ripser.py rounds them to float32): on ten inputs
(circle, dogbone, ellipse, sphere and its first 50 points, the two rings, a
lattice, a random cloud; fields 2, 3, 5, 7; H1 and H2), ripser.py's own
cocycles pass the checker on its float32 filtration (a check of the
checker), its diagram is the float32 rounding of ours, its cocycles pair
invertibly with our cycles, and 205 of them are cohomologous to ours at the
birth complex `K_b`, the one place the two are determined to agree: two
representatives of a bar differ by cocycles of bars born at or after `b` and
dying at or after `d`, which vanish on `K_b` unless such a bar shares the
birth value. The remaining group, the lattice's nine bars of one value, is
not determined.

In Rust, `rust/tda-core/tests/rips_representatives.rs` builds the explicit
complex of 1,240 random small inputs (points and distance matrices, ties,
fields 2, 3, 5, 7, 46337 and 2^31 − 1) and checks the same conditions with dense ranks, plus the
distance-matrix path and dimension subsets against the full call. Unit tests
in `reps.rs` check that compacting at every step changes no output, that the
memory bound refuses instead of aborting, and that the cycles of the
collapsed filtration (the fallback) are cycles at the birth that pair
invertibly with the uncollapsed cocycles, bar value by bar value.

## What is not claimed

- Not shortest, minimal or canonical. A shorter homologous cycle may exist;
  a different `maxEdgeLength`, `coeff` or `maxDim` may give a different loop for the
  same bar; for a cloud with several holes the cycles are one of many valid
  bases. The cycles are not the old Ripser build's (both pass the same
  checks) and the cocycles are not ripser.py's (cohomologous at the birth
  where that is determined).
- No cycle for an essential class (cocycles do have one).
- Not every input: past the 256 MiB bound cocycles are refused (cycles fall
  back to the collapse); `ripsPersistence` without `representatives` still
  gives the diagram.
- The pairing of a cocycle and a cycle of different bars is not zero in
  general; it is zero when the cycle's bar is born strictly earlier (the
  cycle lies below the cocycle's support).

## Cost

`benchmarks/benchmark_rips_representatives.mjs`
(`benchmarks/benchmark_results_rips_representatives.json`), medians of 5
after 2 warmups, release build, Node v24.4.0, Apple M2 Ultra, other work
running (load average 9 to 11). "Ripser" is the removed path, timed on the
build it was recorded from (07d79435) right before, every dimension; the
other columns are this build. Milliseconds:

| fixture | n | maxDim | threshold | Ripser cycles | pairs only | cycles | cycles, H1 | cocycles |
|---|---|---|---|---:|---:|---:|---:|---:|
| noisy_circle_2d | 60 | 1 | enclosing | 1.59 | 0.44 | 0.40 | 0.39 | 0.27 |
| ellipse_2d | 60 | 1 | enclosing | 1.00 | 0.09 | 0.11 | 0.12 | 0.11 |
| dogbone_2d | 66 | 1 | enclosing | 1.24 | 0.12 | 0.14 | 0.15 | 0.12 |
| sphere_3d | 150 | 1 | 0.7 | 4.07 | 0.29 | 0.46 | 0.43 | 0.28 |
| sphere_3d | 150 | 1 | enclosing | 11.09 | 0.67 | 0.81 | 0.86 | 0.73 |
| sphere_3d | 150 | 2 | 0.45 | 3.24 | 0.22 | 0.29 | 0.26 | 0.19 |
| sphere_3d | 150 | 2 | enclosing | 268.66 | 39.29 | 65.19 | 64.24 | 64.58 |
| dense_ring_sparse_ring_3d | 240 | 1 | enclosing | 20.46 | 2.00 | 2.15 | 2.11 | 2.05 |
| dense_ring_sparse_ring_3d | 240 | 2 | 0.6 | 31.86 | 0.52 | 1.46 | 1.48 | 1.49 |

Against ripser.py 0.6.15 `ripser(X, maxdim=1, coeff=2, do_cocycles=True)`
(no threshold on either side), with the protocol and harness of the
`bench/python-comparison` branch (`benchmarks/python_comparison/`, bare
calls on the same input files, 7 alternated rounds, agreement checked
outside the timer, load average 10 to 14; ours asks for H1 representatives,
as the rows there did). Minimum / median milliseconds, ratio of medians =
ripser.py / ours:

| input | ripser.py cocycles | ours, cycles | ratio | ours, cocycles | ratio |
|---|---:|---:|---:|---:|---:|
| 200-point torus, points | 12.33 / 12.63 | 2.07 / 2.19 | 5.77 | 1.98 / 2.02 | 6.25 |
| 200 x 200 matrix | 11.45 / 12.11 | 2.14 / 2.22 | 5.46 | 2.01 / 2.04 | 5.95 |
| 1,000-point torus, points | 795.41 / 829.98 | 133.48 / 138.91 | 5.97 | 136.46 / 139.30 | 5.96 |
| 1,000 x 1,000 matrix | 803.91 / 833.52 | 141.20 / 147.87 | 5.64 | 141.56 / 146.55 | 5.69 |

The removed Ripser path measured 0.78 / 0.67 / 0.70 / 0.73 in the same rows
(ripser.py faster). On feat/rust-representatives, rows `:objects` that
materialized every representative object inside the timer added about 0.1 ms
at 200 points and at most 2 ms at 1,000 (two runs). The committed harness
has no such rows.

The integrated build (integrate/engine-2026-10) was measured with the
committed harness: `benchmarks/python_comparison/RESULTS.md`, run
`integrated`, 2026-10-05, load 8 to 23. In the same four rows, the ratios
were 5.95 / 5.65 / 6.12 / 5.93 for cycles and 6.48 / 6.49 / 5.96 / 5.96 for
cocycles.

## History

- 2026-09: representative cycles added on a vendored Ripser (master
  `01add51`, with a hand back-port of the `tight-representative-cycles`
  branch, `f545200`), float32 values.
- 2026-10-05 (engine routing): that copy switched to double; Rips persistence
  itself moved to the Rust core.
- 2026-10-05: representatives moved to the Rust core, cocycles added, the
  vendored Ripser removed with its build flags and the four Ripser files the
  package shipped. The module (`persistent_cohomology.wasm` then; `tda.wasm`
  since 0.3.0) went from 1,588,901 to 1,566,706 bytes (gzip -9 571,178 ->
  565,633; brotli 424,860 -> 421,038). Migration table in docs/DEVELOPMENT_HISTORY.md.
- 0.3.0: the representatives are the `representatives` option of
  `ripsPersistence` (`{ kind, dims }`), indexed within each dimension's
  pairs (`dims`, `pairIndex`, `births`, `deaths`); coefficient fields up to
  2^31 − 1. Migration table in docs/DEVELOPMENT_HISTORY.md (2026-10-10).
