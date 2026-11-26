---
title: Commutative ladders
description: Persistence modules over the commutative ladder CL(n) from a ladder filtration, the exact decomposition for n ≤ 4 and the interval approximation with its connected persistence diagram for any n.
---

:::caution[Experimental as a whole]
`@topolab/tda/ladder` is experimental: its options, defaults or result shapes can change in any release. See [Overview](/) for the stability labels.
:::

## What is computed

`@topolab/tda/ladder` computes persistence modules over the commutative ladder CL(n) from data. Two computations, both over GF(p) and both by zigzag persistence of subcomplexes of the input (the representation of CL(n), its bases and matrices, is never formed):

- **`decomposeCL4`**, CL(n) for n ≤ 4, exact: the multiplicity of each of the 76 indecomposables of CL(4) (55 intervals and the 21 non-intervals N1…N21) in `H_q` of a ladder filtration, from the ranks of the 76 alternating zigzag courses and the inverse of their 76 × 76 matrix (§4.1). CL(1), CL(2) and CL(3) embed in CL(4) by extension by zero, and the summands are reported on CL(n) (3, 11 and 29 indecomposables).
- **`intervalApproximation`** and **`connectedPersistenceDiagram`**, CL(n) for any n: the source-sink interval approximation δ (Definition 3.25, Remark 3.26) and the connected persistence diagram (Definitions 4.5, 4.7), written as a `topolab.cpd.v1` record.

The mathematics is from [Hiraoka, Nakashima, Obayashi and Xu 2023](/references/#hiraoka-nakashima-obayashi-and-xu-2023) (arXiv:2310.03649, v2 numbering), with [Escolar and Hiraoka 2016](/references/#escolar-and-hiraoka-2016) for the commutative ladders of finite type, [Dey, Kim and Mémoli 2022](/references/#dey-kim-and-mémoli-2022) for the full-interval multiplicity as a zigzag rank, and [Dey and Hou 2022](/references/#dey-and-hou-2022) for the zigzag conversion.

## Loading

The ladder engine is a WebAssembly module of its own (`@topolab/tda/ladder.wasm`, about 0.19 MB), loaded apart from the root's, with its own `load`, `unload`, `isLoaded` and `version`. They behave as the root's: `load(source?)` reads `ladder.wasm` next to the package's code when no source is given, a second call once it is loaded returns the same promise, and concurrent calls with different sources behave as the root's. See [Getting started](/getting-started/).

## Input: a ladder filtration

A ladder filtration is one simplicial complex in which every simplex carries the column (1..n) at which it enters the **lower** row and the column at which it enters the **upper** row (0 for never). The complex at vertex `(c, r)` of CL(n) holds the simplices that entered row `r` at a column `≤ c`. This is the general model (5.1) of the paper.

```ts
interface LadderFiltration {
  readonly n: number;
  readonly simplices?: ReadonlyArray<ReadonlyArray<number>>; // vertex lists, or:
  readonly offsets?: ArrayLike<number>;                      // count + 1 entries starting at 0
  readonly vertices?: ArrayLike<number>;                     // the concatenated vertex lists
  readonly lower: ArrayLike<number>;                         // entry column in the lower row, 0 = never
  readonly upper: ArrayLike<number>;                         // entry column in the upper row, 0 = never
}
```

Each simplex's vertices may come in any order (the engine sorts them). The engine refuses input that violates:

- closure: every codimension-1 face of a listed simplex is listed;
- monotonicity: a face enters no later than its coface, in both rows;
- the upper row contains the lower: `upper(σ) ≤ lower(σ)` ("never" is larger than every column);
- vertices distinct within a simplex, no simplex listed twice, columns in `0..n`, `p` a prime below 2^31.

A wrong type, or an option the function does not take, is a `TypeError`; a value out of range (`coeff` not a prime from 2 to 2^31 − 1, `dim` negative or above 61, `n` above 4 for `decomposeCL4`) a `RangeError`, each naming the parameter. Input the engine refuses is a `RangeError` carrying the engine's message (`invalid input: …`); any other engine failure is an `Error`. An allocation trap replaces the instance and throws `TOO_LARGE`; the next call needs no `load()`.

Vertices of CL(n) are written `[column, row]`, row 1 the lower row. `flattenLadderFiltration(f)` returns the flat form the engine takes (`FlatLadderFiltration`, `Uint32Array` fields), without a copy when it already is flat.

## Example

`ripsThinningLadder` builds the thinning model (§5.2 of the paper) with Vietoris–Rips complexes: the upper row is the Rips filtration of the cloud, the lower row the Rips filtration of the points kept, both at the given edge lengths. Rips of a subset is the full subcomplex of Rips of the whole cloud, so the rows nest.

```js
import { pointCloud } from '@topolab/tda';
import { load, ripsThinningLadder, decomposeCL4, intervalApproximation, connectedPersistenceDiagram, intervalName } from '@topolab/tda/ladder';

await load();

// Upper row: the octagon; lower row: every other point of it (a square). Rips at four edge lengths.
const rows = [];
for (let i = 0; i < 8; i++) rows.push([Math.cos((2 * Math.PI * i) / 8), Math.sin((2 * Math.PI * i) / 8)]);
const ladder = ripsThinningLadder(pointCloud(rows), { keep: rows.map((_, i) => i % 2 === 0), edgeLengths: [0.8, 1.5, 1.9, 2.1] });
console.log(ladder.n, ladder.lower.length);     // 4, 92

// The octagon's loop persists from column 1 to 2, the square's at 2 to 3, and the inclusion maps one onto the other at column 2.
const d = decomposeCL4(ladder, { dim: 1 });
console.log(d.summands.map((s) => `${s.name} × ${s.multiplicity}`)); // ['[1,2]_2 ⊔ [2,3]_1 × 1']
console.log(d.isIntervalDecomposable);          // true

const a = intervalApproximation(ladder, { dim: 1 });
console.log(a.intervals.filter((iv, i) => a.delta[i] !== 0).map(intervalName)); // ['[1,2]_2 ⊔ [2,3]_1']
const record = connectedPersistenceDiagram(a, { title: 'Octagon and its square', provenance: 'Rips thinning of a regular octagon' });
console.log(record.schema, record.couplings.length); // 'topolab.cpd.v1', 1
```

`pointCloud` comes from the root entry point; it needs no module. The [coupled alpha complex](/guides/coupled-alpha/) gives a ladder filtration from alpha complexes in one call; `ripsThinningLadder` uses Rips because the alpha complex of a subset is not a subcomplex of the alpha complex of the whole cloud.

## Functions

| Function | Returns |
|---|---|
| `ripsThinningLadder(cloud, opts)` | The thinning ladder of a point cloud, a `FlatLadderFiltration`. |
| `flattenLadderFiltration(f)` | The flat form of a filtration (no copy when it already is flat). |
| `decomposeCL4(f, opts)` | `CL4Decomposition`: `n`, `dim`, `coeff`, the 76 `courseRanks`, the 76 `multiplicities` on CL(4), the `summands` with non-zero multiplicity named and placed on CL(n) (with their CL(4) names), and `isIntervalDecomposable`. The engine refuses (throws) rather than return a non-integral or negative multiplicity. |
| `intervalApproximation(f, opts)` | `IntervalApproximation`: `n`, `dim`, `coeff`, every interval of CL(n) (`[b,d]_1`, `[b,d]_2`, then two-row, each lexicographic), `compressed` (the ξss-compressed multiplicity, Definition 3.16), `delta` (δ, Definition 3.25; may be negative), `deltaTilde` (δ̃, Definition 4.5; on a row, that row's persistence diagram, Proposition 4.6) and `hasNegative` (a negative δ: by Proposition 6.2 the module has a non-interval summand). From `n(n+1)/2` zigzag persistence computations. |
| `connectedPersistenceDiagram(a, meta)` | The connected persistence diagram (Definition 4.7) as a `topolab.cpd.v1` record (`CpdRecordV1`). `meta` gives `title` and `provenance` (one sentence: where the numbers came from), both non-empty, and optionally `rows` (descriptions of rows `1` and `2`; a row left out keeps its default), `generator` and `synthetic` (`true` for invented multiplicities, an example; default `false`). A key `meta` does not have, or an `a` that is not an interval approximation of a ladder of length 2 or more, is refused. |
| `courseRank(f, labels, opts)` | The course function (4.1) of `H_q`: the multiplicity of the longest interval in the tour along an alternating zigzag course, labels as `[column, row]` (`F(1) → F(2) ← F(3) → …`). One zigzag computation. |
| `intervalName(iv)` | `[b,d]_1`, `[b,d]_2` or `[b2,d2]_2 ⊔ [b1,d1]_1`; `iv` must be a `LadderInterval` (below), or the call is refused. |
| `cl4Catalogue()` | The 76 indecomposables (decomposition order) and the 76 courses. |
| `clnCatalogue(n)` | The indecomposables of CL(n), `n ≤ 4`, in the order of their extensions by zero in `cl4Catalogue`: 3, 11, 29 and 76 of them for n = 1…4. |

A `LadderInterval` is `{ upper: [birth, last] | null, lower: [birth, last] | null }` with **inclusive** ends, and a two-row interval satisfies `upper.birth ≤ lower.birth ≤ upper.last ≤ lower.last` (4.2). For n < 4, non-intervals are named `N[upper row/lower row]` by their CL(n) dimension vector: CL(3) has two, `N[121/011]` and `N[110/121]` (Remark 6.1); CL(1) and CL(2) have none.

## Options

`LadderOptions`, taken by `decomposeCL4`, `intervalApproximation` and `courseRank`:

| Option | Type | Default | Meaning |
|---|---|---|---|
| `dim` | `number` | required | The homology dimension q, an integer from 0 to 61 (a simplex has at most 64 vertices). |
| `coeff` | `number` | 2 | The prime p of the coefficient field GF(p), from 2 to `2^31 − 1`. |

`RipsThinningOptions`:

| Option | Type | Default | Meaning |
|---|---|---|---|
| `keep` | `ArrayLike<boolean \| number>` | required | Whether each point survives the thinning (is in the lower row's cloud), one entry per point: `true` or `1` to keep it, `false` or `0`. |
| `edgeLengths` | `ArrayLike<number>` | required | The edge lengths `ℓ_1 < … < ℓ_n`, finite, non-negative and strictly increasing: a simplex enters at the first `ℓ_i` at least its diameter (its longest edge). |
| `maxSimplexDim` | `number` | 2 | The largest simplex dimension built (H_q needs q + 1), an integer from 0 to 8. |

## Conventions

- **Deaths in the record are exclusive.** Interval ends are inclusive inside the engine; `connectedPersistenceDiagram` converts: the interval `[b, d]` of a row is the point `(b, d + 1)`, and a two-row interval `[b2,d2]_2 ⊔ [b1,d1]_1` is the coupling from `(b2, d2 + 1)` to `(b1, d1 + 1)`. Zero multiplicities are omitted; couplings may be negative.
- **Columns, not scales.** A ladder filtration is indexed by column; the scale at each column (edge length, squared radius) is whatever the caller used to assign columns.
- **The field matters.** The engine takes any GF(p), `p < 2^31`, and results can depend on `p`. The engine's 21 non-interval representatives are bricks over every field (their integer endomorphism systems have all invariant factors 1), so the course matrix is the same over GF(2), 3, 5, 7, 32749 and 2^31 − 1.

## Not computed

Essential assignments other than ξss (ξcc, ξtot, boundary caps) and partial interval approximations (§3.3); other orientations of the ladder (only the equi-oriented CL(n)); representative cycles for bars or summands. The `n(n+1)/2` zigzags are independent but run one after another, in one thread.

## Speed

Measured 2026-10-04 on a pre-release build of the ladder engine, on Apple silicon (macOS arm64, Node 24.4.0), WebAssembly, median of 3 after one warm-up, H1 over GF(2), every other point kept, on Rips thinning ladders (ℓ is the largest edge length). The table will be updated from a run on the published 0.3.0 build.

| Cloud | Simplices | CL(4) | CL(8) | CL(16) | CL(4) decomposition |
|---|---:|---:|---:|---:|---:|
| noisy circle, 60 points, ℓ ≤ 1.2 | 4,573 | 17 ms | 53 ms | 219 ms | 112 ms |
| dogbone_2d, 66 points, ℓ ≤ 1.3 | 17,158 | 224 ms | 625 ms | 2.3 s | 0.96 s |
| noisy circle, 120 points, ℓ ≤ 1.2 | 36,270 | 1.0 s | 0.98 s | 4.2 s | 2.9 s |
| noisy circle, 200 points, ℓ ≤ 0.6 | 37,622 | 294 ms | 834 ms | 3.5 s | 1.7 s |
| noisy circle, 300 points, ℓ ≤ 0.45 | 70,200 | 584 ms | 1.8 s | 7.3 s | 3.4 s |

The CL(n) columns are the interval approximation. GF(3) cost 7–20 % more than GF(2). The cost is `n(n+1)/2` zigzags (76 for the CL(4) decomposition), each roughly linear in the insertions and removals of its walk.

## Limits

`intervalApproximation` returns one entry per interval of CL(n), n(n + 1) one-row and C(n + 3, 4) two-row intervals, and fills them from `n(n+1)/2` zigzags whose walks grow with n: its memory grows as n⁴ and its work faster, roughly as n⁶ on a filtration that grows with n. Its interval count is checked before anything is allocated, so a ladder too long for the module's memory (n = 100,000, say) is refused with `TOO_LARGE` rather than a trap; well below that size, the work is what limits a long ladder. `decomposeCL4` takes CL(1) to CL(4), `dim` is at most 61, and a simplex has at most 64 vertices.

API: [`@topolab/tda/ladder`](/api/js/).
