---
title: Box filtration
description: The box filtration of points in two or three dimensions, a nerve of growing axis-aligned boxes with values on a grid of steps.
---

## What is computed

`boxFiltration` builds the box filtration of a point cloud in two or three dimensions, written from the definitions of Alvarado, Gupta and Krishnamoorthy, *Box Filtration*, [arXiv:2404.05859](/references/#alvarado-gupta-and-krishnamoorthy); `boxFiltrationPersistence` builds and reduces it in one call, with homology up to `maxSimplexDim`.

Each point starts as a degenerate box and grows, one step of `stepSize` (π in the paper) at a time, inside the ℓ∞ ball of radius `j · stepSize` around itself. Growth is worth taking when it covers other points, each worth `growth` (the paper's α), for less than it costs in added width, each unit of which costs `1 − growth`. Because the boxes grow asymmetrically and at different rates per axis, the cover adapts to how the points are laid out. A simplex enters when its boxes first intersect. Values are on scale `'growthRadius'`, the ℓ∞ radius `j · stepSize` within which the boxes grow; vertex `i` is the box grown from point `i`.

**This one is a nerve.** Axis-aligned boxes have the Helly property axis by axis, so a family of boxes that intersects pairwise already shares a common point (the paper's Lemma 2.24). The flag complex of the box-intersection graph therefore is the nerve of the cover, and the nerve lemma applies in full; the [wing](/guides/wing-complex/) and [Rips-type ellipsoid](/guides/ellipsoid-complexes/) complexes are flag complexes with no nerve claim available.

## Example

```js
import { load, pointCloud, boxFiltration, boxFiltrationPersistence } from '@topolab/tda';

await load();

const rows = [];
for (let i = 0; i < 12; i++) rows.push([Math.cos((2 * Math.PI * i) / 12), Math.sin((2 * Math.PI * i) / 12)]);
const points = pointCloud(rows);
const opts = { stepSize: 0.1, growth: 0.5, maxSimplexDim: 2 };

const box = boxFiltration(points, opts);
console.log(box.numSteps, box.numEdges, box.diagnostics.iterationCapHits); // 19, 66, 0

// Every value is a whole number of steps times stepSize: steps 9 and 14 here (14 · 0.1 is 1.4000000000000001 in double).
const D = boxFiltrationPersistence(points, opts);
console.log(Array.from(D.pairs[1]));            // [0.9, 1.4000000000000001]
```

The fused call has the pairs `persistence(boxFiltration(…))` has, and with `complex: true` it also returns the box filtration, extras included:

```js
import { load, pointCloud, boxFiltration, boxFiltrationPersistence, persistence } from '@topolab/tda';

await load();

const rows = [];
for (let i = 0; i < 12; i++) rows.push([Math.cos((2 * Math.PI * i) / 12), Math.sin((2 * Math.PI * i) / 12)]);
const points = pointCloud(rows);
const opts = { stepSize: 0.1, growth: 0.5, maxSimplexDim: 2 };

const D = boxFiltrationPersistence(points, { ...opts, complex: true });
console.log(D.complex.numSteps, D.complex.filtrations.length);      // 19, 298
console.log(Object.keys(boxFiltrationPersistence(points, opts)));    // ['pairs', 'scale', 'coeff']

const E = persistence(boxFiltration(points, opts));
console.log(D.pairs.every((p, k) => p.length === E.pairs[k].length && p.every((x, i) => x === E.pairs[k][i]))); // true
```

## Values are multiples of `stepSize`

This is the construction, not a rounding artefact: boxes grow in whole steps, so every birth and death is exactly `j · stepSize`, on the grid `{0, stepSize, …, numSteps · stepSize}`.

- A bar one step long means "appeared and vanished between two consecutive grid values". It is a statement about the resolution chosen, not about noise.
- Halving the step doubles the resolution and roughly doubles the cost. On a dogbone-shaped test cloud at `growth` 0.5, a step of 0.3 loses the neck-corridor loop entirely, 0.1 shows all three features at 2, 2 and 1 steps, and 0.05 shows them at 4, 4 and 2.
- Diagrams computed at different step sizes are not comparable bar for bar; a bottleneck distance between them largely measures the difference in grids. Compare diagrams only at equal `stepSize`.

## The result

`boxFiltration` returns a `BoxFiltration`: the complex's arrays and scale, plus

| Field | Meaning |
|---|---|
| `numSteps` | m, the number of growth steps taken. |
| `stepSize` | π, the growth increment and the grid spacing. |
| `growth` | The growth aggressiveness the boxes were grown with. |
| `maxBirthStep` | The last step at which an edge entered: the last interesting scale. |
| `numEdges` | Edges of the 1-skeleton, before the dimension cap. |
| `boxes` | Only with `boxes: true`: `boxes[step][i]`, box `i` at value `step · stepSize`, a `BoxExtent` `{ lower, upper }` with one coordinate per axis for each corner. |
| `diagnostics` | `expansions` (growth subproblems solved, `numBoxes · numSteps`), `descentSteps` (steepest-descent moves summed over all of them, a cost measure) and `iterationCapHits`, which must be 0: a subproblem that stalled numerically, whose box may be smaller than the paper's rule prescribes. |

`boxes: true` is opt-in because it costs `(numSteps + 1) · n` box records; it is for renderers that draw the cover growing. The build itself holds every box at every step whether or not `boxes` returns them, so the step limit applies with `boxes: false` too: `(numSteps + 1) · n · 2d` box coordinates of 2^28 or more are refused with a `RangeError` whose message starts with `input too large:`. A larger `stepSize` or a smaller `maxSteps` takes fewer steps.

## Behaviour

- **2D and 3D only**, point cover only. The paper's pixel cover, its cover-graph construction and k-optimal expansion are not implemented.
- **Duplicate points are accepted** and connect at value 0, as do collinear clouds and a single point. A duplicate is two cover elements that always coincide. (The [k-fold cover](/guides/k-fold-cover/) refuses duplicates.)
- **Reproducible bit for bit** on all input, degenerate included. The step index is an integer, box corners come from closed-form interval arithmetic, and the intersection tests are exact interval comparisons with no epsilon.
- **`growth` is the parameter that matters.** At 0 boxes never grow and the complex stays discrete; at 1 every box fills its whole neighbourhood, which makes the result the ℓ∞ Rips filtration sampled on the grid. The paper's experiments use values around 0.5.
- **Uncapped runs end in a complete complex**, because the paper's m is the first step whose neighbourhood covers the whole cloud. `maxSteps` stops earlier; `maxBirthStep` reports the last step at which an edge entered.
- **No LP solver ships.** The paper solves a linear program per box per step. That program does not separate per coordinate, but its objective is L♮-convex, so exact steepest descent with a closed-form line search finds the global optimum, and an exact zero-cost widening pass replaces the paper's binary search for the largest optimal box.

## Options

| Option | Functions | Type | Default | Meaning |
|---|---|---|---|---|
| `stepSize` | both | `number` | required | π > 0, finite: the growth increment and the grid of values. |
| `growth` | both | `number` | required | The growth aggressiveness, in [0, 1]. |
| `maxSteps` | both | `number` | the paper's m | Stop after this many steps, a positive integer. The default is the first step whose neighbourhood covers the whole cloud. |
| `maxSimplexDim` | both | `number` | 3 | Largest simplex dimension, a non-negative integer. |
| `boxes` | both | `boolean` | `false` | Also return every box at every step. |
| `coeff` | `boxFiltrationPersistence` | `number` | 2 | The prime `p` of the field `Z/p`, from 2 to 2^31 − 1. |
| `complex` | `boxFiltrationPersistence` | `boolean` | `false` | Also return the box filtration, as `boxFiltration` returns it. |
| `minPersistence` | `boxFiltrationPersistence` | `number` | 0 | Leave out the finite pairs with `death − birth <= minPersistence`; essential pairs are always kept. |

## See also

- [Filtrations and scales](/concepts/filtrations-and-scales/): the `'growthRadius'` scale; flag complexes and nerves.
- [API reference](/api/js/): `boxFiltration`, `boxFiltrationPersistence`, `BoxFiltration`, `BoxFiltrationOptions`, `BoxExtent`, `BoxFiltrationDiagnostics`.
