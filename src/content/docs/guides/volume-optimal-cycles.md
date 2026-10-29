---
title: Volume-optimal cycles
description: Inverse persistent homology for codimension-1 features of convex triangulations, the merge-tree method of Obayashi, returning the tightest cycle and the volume it bounds.
---

:::caution[Experimental]
The merge-tree method covers (n − 1)-homology on triangulations of convex domains in Rⁿ only. It is not the general-q volume-optimal cycle, and its results are not claimed to equal HomCloud's.
:::

## What is computed

Given a finite pair of `H_dim`, `volumeOptimalCycles` returns the cycle that bounds the smallest volume, and that volume as a list of top-dimensional simplices. It follows the merge-tree / Alexander-duality method of [Obayashi 2018](/references/#obayashi-2018) (SIAM J. Appl. Algebra Geometry, arXiv:1712.05103, §5: Algorithm 3, Theorem 9), with its own merge tree and no LP solver.

For a finite pair (b, d) in D_q, a persistent volume is a (q + 1)-chain that contains the death simplex, whose boundary vanishes on all q-simplices strictly between birth and death, and whose boundary is non-zero on the birth simplex (Obayashi, Definition 2). The optimal volume minimizes the ℓ⁰ size of that chain; the volume-optimal cycle is its boundary.

For (n − 1)-homology of a triangulation of a convex set in Rⁿ (every lower simplex a face of an n-simplex; alpha and Delaunay subcomplexes qualify), Alexander duality identifies D_(n−1) with the 0th persistent cohomology of the dual filtration. The merge tree is built on the n-cells plus an exterior cell by walking the filtration backwards; each finite tree edge is a pair, its optimal volume the descendant n-cells of the death cell, its cycle the Z/2 boundary of that volume. The cost is essentially linear in the number of n-simplices (union-find with path compression).

## Example

```js
import { load, flatten, materialize, volumeOptimalCycles } from '@topolab/tda-wasm';

await load();

// A hollow tetrahedron: the last triangle closes the shell at 3, the solid fills it at 4, so H2 has one bar (3, 4).
const simplices = [
  { vertices: [0], filtration: 0 },
  { vertices: [1], filtration: 0 },
  { vertices: [2], filtration: 0 },
  { vertices: [3], filtration: 0 },
  { vertices: [0, 1], filtration: 1 },
  { vertices: [0, 2], filtration: 1 },
  { vertices: [0, 3], filtration: 1 },
  { vertices: [1, 2], filtration: 1 },
  { vertices: [1, 3], filtration: 1 },
  { vertices: [2, 3], filtration: 1 },
  { vertices: [0, 1, 2], filtration: 2 },
  { vertices: [0, 1, 3], filtration: 2 },
  { vertices: [0, 2, 3], filtration: 2 },
  { vertices: [1, 2, 3], filtration: 3 },
  { vertices: [0, 1, 2, 3], filtration: 4 }
];

// The complex goes in as typed arrays (flatten() a list); the cycles come back as typed arrays, and materialize() builds the objects.
const complex = flatten(simplices);
const [shell] = materialize(volumeOptimalCycles(complex, { dim: 2 }));
console.log(shell.found, shell.dim);            // true, 2
console.log(shell.birth, shell.death);          // 3, 4
console.log(shell.cycleVertices);               // [0, 1, 2, 3]
console.log(shell.cycleSimplices);              // [[0, 1, 2], [0, 1, 3], [0, 2, 3], [1, 2, 3]]
console.log(shell.volumeSimplices);             // [[0, 1, 2, 3]]

// The same answer for one pair you already have from persistence():
const [one] = materialize(volumeOptimalCycles(complex, { dim: 2, pair: [3, 4] }));
console.log(JSON.stringify(one) === JSON.stringify(shell)); // true
```

`cycleSimplices` is the boundary you draw; `volumeSimplices` is what it encloses. A builder's result goes in as it comes:

```js
import { load, pointCloud, alphaComplex, volumeOptimalCycles, materialize } from '@topolab/tda-wasm';

await load();

// A regular tetrahedron: its four faces close a cavity at squared radius 8/3, the solid fills it at 3.
const points = pointCloud([[1, 1, 1], [1, -1, -1], [-1, 1, -1], [-1, -1, 1]]);
const cycles = volumeOptimalCycles(alphaComplex(points), { dim: 2 });
console.log(Array.from(cycles.births), Array.from(cycles.deaths)); // [2.6666666666666665], [3]
// One row of dim + 2 = 4 vertex ids per volume simplex.
console.log(Array.from(cycles.volumeVertices)); // [0, 1, 2, 3]
console.log(materialize(cycles)[0].volumeSimplices); // [[0, 1, 2, 3]]
```

Births and deaths are in the complex's own scale: squared radii for an alpha complex.

## Options

| Option | Type | Default | Meaning |
|---|---|---|---|
| `dim` | `number` | required | The homology dimension `n − 1` of a triangulation of a convex domain in Rⁿ, a non-negative integer. |
| `pair` | `[number, number]` | every finite pair | One finite pair `[birth, death]`: find its cycle only. |
| `minPersistence` | `number` | 0 | Without `pair`, leave out the pairs with `death − birth <= minPersistence` and their cycles (GUDHI's `min_persistence`); `pair` itself is always answered. A finite number `>= 0`. |

## Result

`VolumeOptimalCycles` is typed arrays: `dim`, `births`, `deaths`, `found`, and for result `r`:

- the volume n-simplices, rows `volumeOffsets[r] .. volumeOffsets[r + 1]` of `volumeVertices` (`dim + 2` ids a row);
- the boundary (n − 1)-simplices, rows `boundaryOffsets[r] .. boundaryOffsets[r + 1]` of `boundaryVertices` (`dim + 1` ids a row);
- the cycle's distinct vertices, `cycleVertices[cycleVertexOffsets[r] .. cycleVertexOffsets[r + 1]]`.

`materialize()` shapes them into `VolumeOptimalCycle` objects: `dim`, `birth`, `death`, `cycleVertices`, `cycleSimplices`, `volumeSimplices`, `found`.

Without `pair`, the results are every finite pair's (longer than `minPersistence`), sorted by birth then death; results with equal (birth, death) come in the order the merge tree created them. With `pair`, one result: the matching pair, or the pair echoed with `found[0] === 0` and empty lists. Only pairs of strictly positive lifetime get a volume: a merge whose (n − 1)-face and absorbed n-cell carry the same value is not in the diagram and emits no cycle. On an alpha complex such coincidences are common, because a non-Gabriel face takes its coface's value.

## Input and limits

- The complex is `{ vertices, offsets, filtrations }` (a builder's result, or `flatten()` of a `Simplex[]`). The engine orders and checks it: closed, values non-decreasing from face to coface; a simplex's vertices in any order, none listed twice.
- A `pair` must be finite (a `RangeError` otherwise). Infinite-death pairs have no volume.
- Matching a `(birth, death)` pair uses filtration values with a numerical tolerance; when several simplices share a value, pair identity follows the merge-tree edge, not another library's pair enumeration order.
- A long H1 ring in a 3D alpha complex is not covered: that would need the general-q problem.

## Not implemented

- The general-q ℓ¹ volume-optimal cycles (Obayashi §4), which need a linear-programming solver.
- Stable volumes (Obayashi, *Stable volumes for persistent homology*, 2023, arXiv:2109.11711).
- The LP-based optimal cycles of Escolar and Hiraoka, a different optimality.

## Checks and speed

Results are compared with committed HomCloud outputs on triangle, tetrahedron and square cases; boundary vertex sets are the primary agreement check, births and deaths are compared loosely, since Delaunay and alpha implementations can differ numerically. HomCloud's alpha filtrations also use squared radii by default. In the [benchmarks](/benchmarks/) (one Apple M2 Ultra, Node 24.4.0, one thread, 2026-10-20), ten H2 volume-optimal cycles of an alpha complex were 2.26× faster than HomCloud's in-memory PHTrees route at 10,000 points and 1.23× slower at 100,000 points.

API: [`volumeOptimalCycles`](/api/js/).
