---
title: Vineyards
description: Follow persistence classes through a straight-line homotopy of values on one complex (a simplicial complex, the cubical complex of a sequence of images, or the Rips complex of a moving point cloud) over Z/2, using the transposition update of Cohen-Steiner, Edelsbrunner, and Morozov.
---

:::caution[Experimental]
Vineyards are computed over Z/2 only and do not compute representative cycles. These functions and their results may change in any release.
:::

## What is computed

A vineyard follows the classes of a persistence diagram while the values on one complex change. `vineyard(complex, frames)` takes the complex with its values at time 0 (`complex.filtrations`) and one array of values per later frame: `frames[m]` holds the values at time `m + 1`, one per simplex in the complex's order. Between two frames every value moves on a straight line. Each class traces a *vine*: its birth and death are piecewise linear in time.

The algorithm is that of [Cohen-Steiner, Edelsbrunner and Morozov 2006](/references/#cohen-steiner-edelsbrunner-and-morozov-2006) ("Vines and vineyards by updating persistence in linear time", SoCG 2006): the matrix decomposition behind `persistence` is computed once, at time 0, and repaired each time two simplices adjacent in the filtration order exchange their places, in time linear in the number of simplices, instead of being recomputed. Every case of the paper's Section 3 is handled. Over Z/2.

## Example

```js
import { load, vineyard } from '@topolab/tda';

await load();

// Two points joined by an edge at 2. Point [0] moves from 0 to 1, point [1] from 1 to 0.
const complex = { vertices: [0, 1, 0, 1], offsets: [0, 1, 2, 4], filtrations: [0, 1, 2] };
const V = vineyard(complex, [[1, 0, 2]]);

// Two vines in H0: the component destroyed at the edge, then the essential one.
console.log(Array.from(V.dims), Array.from(V.offsets));  // [0, 0], [0, 3, 6]
// The component that is destroyed is created at the later point: simplex 1 until the two cross at time 0.5, simplex 0 after.
console.log(Array.from(V.times.subarray(0, 3)));          // [0, 0.5, 1]
console.log(Array.from(V.births.subarray(0, 3)));         // [1, 0.5, 1]
console.log(Array.from(V.deaths.subarray(0, 3)));         // [2, 2, 2]
console.log(Array.from(V.birthSimplices.subarray(0, 3))); // [1, 0, 0]
console.log(V.transpositions, V.switches, V.coeff);       // 1, 1, 2
```

For a sequence of images, [`cubicalVineyard`](#images-and-volumes) builds the complex and its values; for moving points, [`ripsVineyard`](#moving-points) does.

## The result

The result is plain data: typed arrays and numbers.

| Field | Type | Meaning |
|---|---|---|
| `dims` | `Uint8Array` | The homology dimension of each vine (constant along it). |
| `offsets` | `Uint32Array` | Length `count + 1`; vine `v` owns the knots `offsets[v] .. offsets[v + 1]`. |
| `times` | `Float64Array` | The time of each knot: frame `m` is at time `m`. Non-decreasing along a vine; two knots may share a time. |
| `births` | `Float64Array` | The birth at each knot. |
| `deaths` | `Float64Array` | The death at each knot, `Infinity` for an essential class. |
| `birthSimplices` | `Uint32Array` | The simplex (an index into the input complex) that creates the class from each knot to the next. |
| `deathSimplices` | `Int32Array` | The simplex that destroys it from each knot to the next, `-1` for an essential class. |
| `transpositions` | `number` | The number of exchanges of adjacent simplices the homotopy made. |
| `switches` | `number` | How many of them switched the pairing (each adds a knot to two vines). |
| `scale` | `Scale` | The complex's `scale`, `'value'` when it has none. |
| `coeff` | `2` | Always 2. |

A vine's knots are, in time order, its state at time 0, at every switch of the pairing that involves it, and at every frame. Between two consecutive knots its birth and death are linear in time, so the knots are the whole vine. Knot times are non-decreasing, not strictly increasing: two knots of a vine share a time when a switch happens at time 0 or at a frame (where values are tied), and when two crossings are equal within rounding. The vines come by dimension, and within a dimension in the order of `persistence(complex)` at time 0: the classes with a death by their death simplex, then the essential classes by their birth simplex.

At a frame, the vines' points with `death > birth` are the pairs of `persistence` of the complex with that frame's values, and at a time between two frames those of the interpolated values. Simplices of equal value keep their relative order (at time 0 the documented order of a complex, see [Filtrations and scales](/concepts/filtrations-and-scales/)), so on tied simplices the simplices that carry a class can differ from the ones `persistence` would pair, while the diagram is the same. Crossing times are computed in double precision: crossings at times equal to within rounding may be taken in either order.

## Images and volumes

`cubicalVineyard(images)` computes the vineyard of a sequence of images or volumes of the same shape, each passed as `{ values, shape }` in the format accepted by `cubicalPersistence`. Every image assigns values to the cells of a single complex, the T-construction cubical complex of the grid: each top-dimensional cell (pixel or voxel) takes its own value, and every lower-dimensional cell takes the minimum value among the top-dimensional cells containing it. At image `m`, the vine points with `death > birth` are the pairs of `cubicalPersistence(images[m])`. Between consecutive images, each cell's value moves linearly; because cell values are interpolated rather than pixel values, a lower-dimensional cell can have a value below the T-construction value it would have in the interpolated image.

```js
import { load, cubicalVineyard } from '@topolab/tda';

await load();

// Three pixels in a row; the two ends exchange their values.
const V = cubicalVineyard([
  { shape: [3], values: Float64Array.of(0, 5, 1) },
  { shape: [3], values: Float64Array.of(1, 5, 0) }
]);
console.log(Array.from(V.births.subarray(0, 3)));     // [1, 0.5, 1]
console.log(Array.from(V.birthCells.subarray(0, 3))); // [4, 0, 0]
console.log(Array.from(V.deathCells.subarray(0, 3))); // [3, 3, 3]
```

The returned object has the fields of a vineyard with cells in place of simplices: `birthCells` (`Uint32Array`) and `deathCells` (`Int32Array`, `-1` for an essential class) hold bitmap positions numbered as in `cubicalComplex(image).cells` (`2 · shape[i] + 1` positions along axis `i`, row-major, so the pixel at `(p0, p1, …)` is the cell at `(2 p0 + 1, 2 p1 + 1, …)`), and `shape` is the common image shape. Every image must have the same shape as `images[0]` and finite values; otherwise `cubicalVineyard` throws a `RangeError` or `TypeError` naming the image (for example, `images[1].shape must be the shape of images[0] ([2, 2]), got [4]`).

## Moving points

`ripsVineyard(clouds, opts)` computes the vineyard of a moving point cloud: `clouds[m]` is a point cloud `{ coords, d }` at time `m` containing the points of `clouds[0]` in the same order. A single complex serves all clouds, containing every simplex of dimension up to `maxDim + 1` and assigning each simplex in each cloud the length of its longest edge there, as `ripsComplex` does. At cloud `m`, the vine points with `death > birth` are the pairs of `ripsPersistence(clouds[m], { maxDim })`. Between consecutive clouds, each simplex's value moves linearly: simplex values are interpolated, not point coordinates.

```js
import { load, ripsVineyard } from '@topolab/tda';

await load();

// A unit square stretched to a 2 × 1 rectangle.
const square = { coords: Float64Array.of(0, 0, 1, 0, 1, 1, 0, 1), d: 2 };
const wide = { coords: Float64Array.of(0, 0, 2, 0, 2, 1, 0, 1), d: 2 };
const V = ripsVineyard([square, wide]);

// The loop: created at the longest side, destroyed at the diagonal.
const [a, b] = [V.offsets[4], V.offsets[5]];
console.log(Array.from(V.births.subarray(a, b))); // [1, 2]
console.log(Array.from(V.deaths.subarray(a, b))); // [1.4142135623730951, 2.23606797749979]
```

The returned object is a vineyard plus `complex`, the shared complex with its values from `clouds[0]` (scale `'edgeLength'`), in the documented order of a complex: `birthSimplices` and `deathSimplices` index into `complex`, and its vertices are point indices.

| Option | Type | Default | Meaning |
|---|---|---|---|
| `maxDim` | `number` | 1 | Maximum homology dimension, an integer from 0 to 9. The complex includes simplices up to dimension `maxDim + 1`. |
| `maxEdgeLength` | `number` | `Infinity` | Non-negative threshold. Keep only simplices whose edges each have length at most `maxEdgeLength` in at least one cloud (the cloud may differ from edge to edge). |
| `minPersistence` | `number` | 0 | Same as for `vineyard`. |

The full complex up to dimension `maxDim + 1` grows with the point count to the power `maxDim + 2`; `maxEdgeLength` bounds its size. Because many simplices in a Rips complex have equal or nearly equal values (for example, every triangle sharing a longest edge has that edge's length), even small point movements reorder many pairs of simplices, and the transpositions that drive the cost (see [Cost and checks](#cost-and-checks)) grow much faster than the complex itself. With a finite `maxEdgeLength`, at each cloud and at every time between consecutive clouds, the complex contains every simplex of value at most `maxEdgeLength` with its exact value. Each vine is therefore exact while `death` is below `maxEdgeLength`, whereas a death at or above `maxEdgeLength` indicates only that the class persists until at least `maxEdgeLength`. Every cloud must have the same number of points and `d` as `clouds[0]`, with finite coordinates.
## Input and errors

- The complex is `{ vertices, offsets, filtrations, scale? }`, as for `persistence`: a builder's result or one built by hand. It must be closed, and monotone at time 0 and at every frame (no face valued above a coface); every value must be finite. Anything else is a `RangeError` naming the simplex, for example `invalid input: frame 1 is not monotone: simplex 2 [0, 1] has the value 1, below the value 2 of its face [1] (simplex 1); a face must enter no later than its cofaces`. These messages number the frames from 0, the complex's own values, so `frames[m]` is frame `m + 1`.
- `frames` is an array of `Float64Array`s or arrays of numbers, each with one value per simplex; otherwise a `TypeError` (`frames must be an array of value arrays …`, `frames[0][1] must be a number, got string 0`) or a `RangeError` (`frames[0] must have one value per simplex (3), got 2`). An empty `frames` is allowed: the vines then have only their knots at time 0.

## Options

| Option | Type | Default | Meaning |
|---|---|---|---|
| `minPersistence` | `number` | 0 | Leave out the vines whose `death − birth` is at most `minPersistence` at every knot; essential vines are always kept. A finite number `>= 0`. Default 0: only the vines that never leave the diagonal are left out. |

A vine that starts on the diagonal and leaves it later is kept: the filter looks at every knot, not at time 0 only.

## Cost and checks

Each transposition costs time linear in the number of simplices in the worst case. The number of transpositions of a frame is the number of pairs of simplices whose order changes, up to n(n − 1)/2 for n simplices, so a homotopy that reorders most of a large complex costs more than computing the diagram again at its end. What the vineyard gives that a recomputation does not is the identity of each class through time.

Memory bounds a vineyard before its fixed limits do (2^25 simplices for `vineyard` and `ripsVineyard`, a T-construction complex below 2^31 cells for `cubicalVineyard`; see [Limits, errors and memory](/concepts/limits-errors-memory/#fixed-limits)). The decomposition keeps R and U, and U records every column addition of the reduction at time 0, which on tied or evenly spread values can outnumber the simplices many times; transpositions then fill both in further. A vineyard whose matrices do not fit in the module's memory throws `TOO_LARGE` (phase `'boundary matrix'`), and the next call works without `load()`. The vineyard of two constant 1500 × 1500 images (9 million cells) and the Rips vineyard of two 300-point planar clouds at `maxDim` 1 (4.5 million simplices) end that way.

In the Rust tests, after every transposition on random simplicial and cubical complexes the maintained pairing equals the from-scratch reducer's on the reordered complex, and the decomposition is checked (D = RU, U upper triangular, R reduced). The package tests compare the vines with `persistence` of the interpolated values at the frames and between them, on moving Rips complexes and on tied integer values.

API: [`vineyard`, `cubicalVineyard`, `ripsVineyard`](/api/js/).
