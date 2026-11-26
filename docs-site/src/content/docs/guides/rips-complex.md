---
title: Rips complex
description: Vietoris–Rips complexes and diagrams of point clouds and distance matrices, with representative cycles or cocycles.
---

## What is computed

`ripsComplex` builds the Vietoris–Rips complex of a point cloud or a distance matrix: every point a vertex at 0, every pair at distance `<= maxEdgeLength` an edge at that distance, every clique of up to `maxSimplexDim + 1` points a simplex at its longest edge. It is a **flag complex**. Values are edge lengths (scale `'edgeLength'`, cutoff `maxEdgeLength`): twice the radius of the balls, so a Rips value is twice the Čech radius of the same balls.

`ripsPersistence` computes the diagram, H0 to H`maxDim`, without building the complex: persistent cohomology with clearing, implicit coboundaries and apparent pairs, written from Bauer's Ripser ([Bauer 2021](/references/#bauer-2021)), with an edge collapse before H2 and up. Distances are computed in double precision in GUDHI's order, so the complex is GUDHI's `Rips_complex`, every value bit, and the diagram is GUDHI's, value for value, on dimensions 0 to `maxDim`.

## Example

```js
import { load, pointCloud, ripsComplex, ripsPersistence, persistence } from '@topolab/tda';

await load();

// Eight points on the unit circle.
const rows = [];
for (let i = 0; i < 8; i++) rows.push([Math.cos((2 * Math.PI * i) / 8), Math.sin((2 * Math.PI * i) / 8)]);
const points = pointCloud(rows);

// The diagram alone: H0 and H1 (maxDim defaults to 1); no complex is built.
const D = ripsPersistence(points);
console.log(D.pairs.map((p) => p.length / 2)); // [8, 1]
// The loop is created with the sides, of length 2 sin(π/8), and destroyed with the chords, 2 sin(3π/8);
// the values are the edge lengths the engine computes from the coordinates.
console.log(Array.from(D.pairs[1]));            // [0.7653668647301798, 1.8477590650225735]

// The complex itself, up to triangles, and its persistence.
const complex = ripsComplex(points, { maxEdgeLength: Infinity, maxSimplexDim: 2 });
console.log(complex.filtrations.length);       // 92
const E = persistence(complex);
console.log(Array.from(E.pairs[1]));           // [0.7653668647301798, 1.8477590650225735]
console.log(E.pairs[1].length / 2);            // 1
```

The classes a truncated complex reports in dimension `maxDim + 1` are not reported by `ripsPersistence`. Within a dimension its pairs come in the engine's order.

## Point clouds and distance matrices

Both functions take a point cloud `{ coords: Float64Array, d }` or a distance matrix `{ distances: Float64Array }`, not both (an object with both is a `TypeError`). Of the `n × n` row-major matrix only the strict lower triangle is read, as GUDHI reads it. `Infinity` is an absent edge; no entry, read or not, may be negative or NaN. Distances between points are computed from squared coordinate differences in double precision, so a cloud with two points whose squared distance overflows (points about 1.3e154 apart) is refused with a `RangeError` that names them and says to rescale the cloud.

`ripsPersistence` keys a simplex of dimension `maxDim + 1` by the rank of its longest edge and the 32-bit colex index of its other vertices, so C(n, `maxDim`) must be below 2^32 for n points: at most 2,954 points at `maxDim` 3, 568 at 4 and 52 at 9 (the [limits page](/concepts/limits-errors-memory/#fixed-limits) has every `maxDim`). A larger input is refused with a `RangeError` whose message starts with `input too large:` and names fewer points or a smaller `maxDim`.

```js
import { load, pointCloud, ripsPersistence } from '@topolab/tda';

await load();

const rows = [[0, 0], [1, 0], [0, 1], [1, 1]];
const a = pointCloud(rows);                                   // { coords: Float64Array(8), d: 2 }
const b = { coords: Float64Array.from(rows.flat()), d: 2 };   // the same cloud from a flat array
const n = rows.length;
const distances = new Float64Array(n * n);
for (let i = 0; i < n; i++) {
  for (let j = 0; j < n; j++) distances[i * n + j] = Math.hypot(rows[i][0] - rows[j][0], rows[i][1] - rows[j][1]);
}

console.log(Array.from(ripsPersistence(a).pairs[1]));             // [1, 1.4142135623730951]
console.log(Array.from(ripsPersistence(b).pairs[1]));             // [1, 1.4142135623730951]
console.log(Array.from(ripsPersistence({ distances }).pairs[1])); // [1, 1.4142135623730951]

// Every result survives structuredClone and postMessage whole.
const copy = structuredClone(ripsPersistence(a));
console.log(copy.pairs[1] instanceof Float64Array, copy.scale, copy.coeff); // true, 'edgeLength', 2
```

## Bars one ulp long

On symmetric input, lengths equal in exact geometry come out one or two ulps apart, and the diagram holds bars about `1e-16` long. `minPersistence` leaves out the finite pairs with `death − birth <= minPersistence`; essential pairs are always kept.

```js
import { load, pointCloud, ripsPersistence } from '@topolab/tda';

await load();

// A triangular lattice: every edge between neighbours has length 1 in exact geometry.
const rows = [];
for (let i = 0; i < 4; i++) for (let j = 0; j < 4; j++) rows.push([i + j / 2, (j * Math.sqrt(3)) / 2]);
const lattice = pointCloud(rows);

console.log(Array.from(ripsPersistence(lattice).pairs[1])); // [0.9999999999999999, 1, 0.9999999999999999, 1, 0.9999999999999999, 1]
console.log(ripsPersistence(lattice, { minPersistence: 1e-12 }).pairs[1].length); // 0
```

## Representatives

`ripsPersistence(points, { representatives })` returns the same pairs (the same multiset, every value bit; the order within a dimension may differ) plus a representative for every pair of the dimensions asked for, as `result.representatives`.

- `{ kind: 'cycles' }`, the default (also `representatives: true`): for every **finite** pair a cycle, a chain with zero boundary present at the birth (for H1 the edges of a loop), the thing to draw.
- `{ kind: 'cocycles' }`: for every pair, essential ones included, the reduction column of the cohomology pass, what ripser.py's `do_cocycles` returns.
- `dims`: the homology dimensions, default every dimension up to `maxDim`; each entry an integer from 0 to `maxDim`; `[]` returns none.

```js
import { load, pointCloud, ripsPersistence, materialize } from '@topolab/tda';

await load();

// Eight points on the unit circle.
const rows = [];
for (let i = 0; i < 8; i++) rows.push([Math.cos((2 * Math.PI * i) / 8), Math.sin((2 * Math.PI * i) / 8)]);
const points = pointCloud(rows);

const result = ripsPersistence(points, { representatives: { dims: [1] } });
// The representatives are typed arrays; materialize() builds the objects.
const [loop] = materialize(result.representatives);
console.log(loop.dim, loop.pairIndex);          // 1, 0
// 2 sin(π/8), the side, and 2 sin(3π/8): the pair result.pairs[1][0], result.pairs[1][1].
console.log(loop.birth, loop.death);            // 0.7653668647301798, 1.8477590650225735
console.log(loop.simplices);                    // [[0, 1], [1, 2], [3, 4], [5, 6], [4, 5], [6, 7], [2, 3], [0, 7]]
console.log(loop.vertices);                     // [0, 1, 2, 3, 4, 5, 6, 7]

const cocycles = ripsPersistence(points, { representatives: { kind: 'cocycles', dims: [1] } });
console.log(materialize(cocycles.representatives)[0].simplices); // [[0, 7], [0, 6], [1, 7]]
```

The eight edges are the octagon itself, in filtration order. Every simplex of a cycle has diameter at most its `birth`, at least one attains it, and the chain is a cycle over `Z/coeff` that becomes a boundary at `death`. The cocycle is the birth edge plus two of the chords: zero on the boundary of every triangle that enters before the death. A cocycle is a function on simplices, not a subset of the cloud: an H1 cocycle sits on the edges that cut a loop. Representatives are neither unique nor the shortest.

How they are computed. The cocycle of a pair is the column its cohomology reduction holds. The cycle comes from a second reduction over the boundary columns of the death simplices alone, which suffices because the pairs are the same in homology and cohomology ([de Silva, Morozov and Vejdemo-Johansson 2011](/references/#de-silva-morozov-and-vejdemo-johansson-2011)); it continues past the pivot and cancels every earlier low it can, the idea of Ripser's `tight-representative-cycles` branch, so the cycle tends to move to early, short simplices. For H0 the cycle of a finite bar is the 0-cycle `[u] − [v]` on the two ends of the death edge; the cocycle is the indicator of the smaller component that edge merges, and of the whole component for an essential class.

Representatives are computed on the uncollapsed filtration, which is slower on dense filtrations in dimension 2 and up. Working columns are bounded at 256 MiB: past that, cocycles are refused with a `RangeError` (`input too large: …`), and cycles in dimensions 1 and up are computed again on the collapsed filtration (still cycles of the Rips complex, of the same bars).

### The typed arrays

`RipsRepresentatives` holds `kind` and, one entry per representative, `dims`, `pairIndex`, `births` and `deaths`: representative `i` stands for pair `pairIndex[i]` of dimension `dims[i]`, so `pairs[dims[i]][2 · pairIndex[i]]` is its birth. Its simplices are `simplexOffsets[i] .. simplexOffsets[i + 1]`, with their coefficients at the same positions of `coefficients`, and their vertex ids, `dims[i] + 1` per simplex and increasing within a simplex (a simplex is oriented by that order), are `vertices[vertexOffsets[i] .. vertexOffsets[i + 1]]`. Representatives come in the order of the pairs, by dimension, then by `pairIndex`.

`materialize(result.representatives)` builds `RipsRepresentative` objects `{ dim, pairIndex, birth, death, simplices, coefficients, vertices }`. Coefficients are in `(−coeff/2, coeff/2]`, all 1 over Z/2.

## Options

`ripsComplex(points, opts)` takes `RipsComplexOptions`:

| Option | Type | Default | Meaning |
|---|---|---|---|
| `maxEdgeLength` | `number` | required | Largest edge kept, positive (`Infinity` keeps every pair). |
| `maxSimplexDim` | `number` | 3 | Largest simplex dimension, a non-negative integer. |

Complexes above 2^25 simplices are refused with a `RangeError` whose message starts with `input too large:`.

`ripsPersistence(points, opts?)` takes `RipsPersistenceOptions`:

| Option | Type | Default | Meaning |
|---|---|---|---|
| `maxDim` | `number` | 1 | The highest homology dimension, an integer from 0 to 9. |
| `maxEdgeLength` | `number` | `Infinity` | Keep the simplices of diameter `<= maxEdgeLength`, non-negative. With `Infinity` the filtration is cut at the enclosing radius, past which every Rips complex is a cone, so no pair is lost. |
| `coeff` | `number` | 2 | The prime `p` of the field `Z/p`, from 2 to 2^31 − 1. |
| `representatives` | `boolean` or `RepresentativesOptions` | `false` | Also return a representative of every pair (above). The representatives of the pairs `minPersistence` leaves out are left out too. |
| `minPersistence` | `number` | 0 | Leave out the finite pairs with `death − birth <= minPersistence`; essential pairs are always kept. |

## Limits

Largest successful calls, measured on an Apple M2 Ultra; the conditions are on [Limits, errors and memory](/concepts/limits-errors-memory/).

| `ripsPersistence`, `maxDim` 1, no cutoff, coeff 2 | Node 24 | Chrome | WebKit | Next size tried |
|---|---:|---:|---:|---|
| points uniform in the unit cube | 8,192 | 8,192 | 8,192 | 16,384: `TOO_LARGE` |
| dense distance matrix of such a cloud | 8,192 | 8,192 | 8,192 | 16,384: `TOO_LARGE` |
| points, with `representatives: { kind: 'cocycles' }` (dims 0 and 1) | 4,096 | 4,096 | 4,096 | 8,192: refused, dimension 1 cohomology exceeded 256 MiB |

## See also

- [Filtrations and scales](/concepts/filtrations-and-scales/): edge lengths against radii.
- [Ellipsoid complexes](/guides/ellipsoid-complexes/): `axes: 1` reproduces `ripsComplex`.
- [API reference](/api/js/): `ripsComplex`, `ripsPersistence`, `RipsPersistenceOptions`, `RepresentativesOptions`, `RipsRepresentatives`, `RipsRepresentative`, `materialize`.
