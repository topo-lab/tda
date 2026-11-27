---
title: Filtrations and scales
description: The data the functions take and return, the scale each filtration value is measured on, flag versus nerve complexes, cutoffs, essential classes and coefficient fields.
---

## Plain data in, plain data out

The functions take and return plain data: typed arrays, numbers, strings, booleans, and arrays and objects of them. A variant of a computation is an option, not another function.

Every result is a plain object with no methods and no memory inside WebAssembly: a copy made when the call returns. Results survive `postMessage` and `structuredClone` whole, and stay valid after `unload()`. `materialize()` builds objects from a complex, from volume-optimal cycles or from Rips representatives, when you ask for them. The one exception is the handle of the experimental [`prepareComplex`](/guides/prepared-complexes/).

### Point clouds and distance matrices

A point cloud is `{ coords: Float64Array, d }`: `n` points of `d` coordinates, row-major (`coords[i·d + c]`). `pointCloud(rows)` converts nested arrays; `{ coords: Float64Array.from(flat), d }` converts a flat array. A plain array as `coords` is a `TypeError`, not converted.

The Rips functions also take a distance matrix `{ distances: Float64Array }`, `n × n` row-major, of which only the strict lower triangle is read (`Infinity` is an absent edge; entries must be non-negative and not NaN). Options such as `weights`, `normals`, `grid` and the pairs given to the diagram functions are a `Float64Array` or an array of numbers (converted).

```js
import { load, pointCloud, ripsPersistence } from '@topolab/tda';

await load();

const rows = [[0, 0], [1, 0], [0, 1], [1, 1]];
const a = pointCloud(rows);                                   // { coords: Float64Array(8), d: 2 }
const b = { coords: Float64Array.from(rows.flat()), d: 2 };   // the same cloud from a flat array
const n = rows.length;
const distances = new Float64Array(n * n);
for (let i = 0; i < n; i++) {
  for (let j = 0; j < n; j++) {
    const dx = rows[i][0] - rows[j][0];
    const dy = rows[i][1] - rows[j][1];
    distances[i * n + j] = Math.sqrt(dx * dx + dy * dy); // correctly rounded in every engine; Math.hypot need not be
  }
}

console.log(Array.from(ripsPersistence(a).pairs[1]));             // [1, 1.4142135623730951]
console.log(Array.from(ripsPersistence(b).pairs[1]));             // [1, 1.4142135623730951]
console.log(Array.from(ripsPersistence({ distances }).pairs[1])); // [1, 1.4142135623730951]

// Every result survives structuredClone and postMessage whole.
const copy = structuredClone(ripsPersistence(a));
console.log(copy.pairs[1] instanceof Float64Array, copy.scale, copy.coeff); // true, 'edgeLength', 2
```

### Images and volumes

An image or volume is `{ values: Float64Array, shape }` in NumPy's order: the last axis varies fastest, so a `height × width` image is `shape: [height, width]`, its pixel `(row, column)` at `values[row · width + column]`, and a volume is `[depth, height, width]`. Up to 16 axes.

:::caution[A reversed shape gives a wrong diagram]
A reversed shape on a non-square image runs and gives a wrong diagram. It does not transpose the picture: it reads the flat array with the wrong stride. Only a square grid is safe from it, which is why such a mistake can pass tests on square images. See [Cubical complexes](/guides/cubical-complexes/).
:::

### Complexes

A filtered simplicial complex is three typed arrays (CSR) and its scale:

```ts
interface Complex {
  vertices: Int32Array;      // the vertex ids of every simplex, concatenated, increasing within a simplex
  offsets: Uint32Array;      // length count + 1: simplex i is vertices[offsets[i] .. offsets[i + 1])
  filtrations: Float64Array; // the value at which simplex i enters
  scale: Scale;              // the quantity the values measure (below)
}
```

Every simplex lists its vertex ids in increasing order, and every builder lists its simplices in one documented order: by value (-0 equal to +0), then by dimension, then lexicographically on the increasing vertex lists. Values never decrease and every face comes before its cofaces. (Where the input's ties are not exact in double precision, the full Čech complex raises a coface to its faces' values; see [Čech and witness](/guides/cech-and-witness/).)

Every function that takes simplices accepts each simplex's vertices in any order and sorts them; a vertex listed twice in one simplex is a `RangeError`. The functions that take a complex (`persistence`, `volumeOptimalCycles`, `materialize`) also accept the three arrays as arrays of numbers, with or without `scale` (`'value'` when absent).

`persistence` takes a complex in which every face of every simplex is listed (its vertices included), no face has a larger value than a coface, no simplex is listed twice or lists a vertex twice, and no value is NaN; anything else is a `RangeError` naming the simplex. Simplex order does not matter. An empty complex has an empty diagram.

`materialize(complex)` gives the `{ vertices, filtration }[]` list; `flatten(simplices, scale?)` turns such a list back into a complex. Some builders return extras beside the arrays: the k-fold cover complex its `mosaicVertices` and `diagnostics`, the box filtration its grid (`numSteps`, `stepSize`, `growth`, `maxBirthStep`, `numEdges`), `diagnostics` and, on request, the grown `boxes`. A cubical complex is `{ shape, cells, dims, filtrations, scale: 'value' }`.

### Diagrams

A diagram is `{ pairs, scale, coeff }`. `pairs[k]` lists the classes of H_k as `[birth, death, birth, death, …]` in a `Float64Array`, one array per dimension from 0 to the highest the call computes (empty arrays included): the complex's top dimension for `persistence`, `maxDim` for `ripsPersistence`, `maxSimplexDim` for a builder's `…Persistence` function (3 for `alphaPersistence`), the number of axes for `cubicalPersistence`. Pairs with `birth = death` are not listed. `coeff` is the field the diagram was computed over.

Within a dimension, `persistence` and the builders' `…Persistence` functions list the finite pairs in the order of their death simplex, then the essential classes in the order of their birth simplex, an order that depends on the complex only; `ripsPersistence` and `cubicalPersistence` list them in their engine's order. The functions that read one dimension (`persistenceLandscape`, `persistenceImage`, `diagramWasserstein`, `diagramBottleneck`) take one array, `D.pairs[k]`.

## Infinite deaths

An essential class has `death = Infinity`. It means the class still persists at the end of the computed filtration, not that it is never destroyed: with a finite cutoff (`maxEdgeLength`, `maxRadius`, `maxSquaredRadius` and the others below) or a truncated `maxSimplexDim`, the class may be destroyed at a larger scale.

## Scales and cutoffs

Every complex and diagram carries the quantity its values measure in its `scale` field, and each quantity has one cutoff name. `scale` is one of seven strings:

| `scale` | Values | Functions | Cutoff |
|---|---|---|---|
| `'edgeLength'` | an edge length, twice a ball radius | `ripsComplex`, `ripsPersistence`, `ellipsoidRipsComplex`, `ellipsoidRipsPersistence` | `maxEdgeLength` |
| `'radius'` | the radius of a ball | `cechComplex`, `cechPersistence`, `delaunayCechComplex`, `ellipsoidCechComplex`, `ellipsoidCechPersistence` | `maxRadius` |
| `'squaredRadius'` | a squared radius, negative at weighted vertices | `alphaComplex`, `alphaPersistence`, `coupledAlphaComplex`, `kFoldCoverComplex`, `kFoldCoverPersistence` | `maxSquaredRadius` |
| `'squaredRelaxation'` | the witness relaxation, a squared length | `witnessComplex` | `maxSquaredRelaxation` |
| `'epsilon'` | the wing length ε | `wingComplex`, `wingPersistence` | `maxEpsilon` |
| `'growthRadius'` | the ℓ∞ radius `j · stepSize` within which the boxes grow | `boxFiltration`, `boxFiltrationPersistence` | `stepSize`, `maxSteps` |
| `'value'` | the caller's own values | `cubicalComplex`, `cubicalPersistence`, `zigzagPersistence`, a complex built by hand | none |

So a Rips value is twice the Čech radius of the same balls, and an alpha value is its square. For ellipsoids the same holds between the two complexes over the same ellipsoids: the ellipsoidal Čech values (radius scale) are half the Rips-type values (edge-length scale).

In a weighted alpha complex a weight is a squared radius, and a vertex enters at minus its weight; this is why `'squaredRadius'` values can be negative. An unweighted vertex enters at `-0`.

The simplex dimension is capped by `maxSimplexDim` (default 3; 2 for the ellipsoid complexes), the homology of `ripsPersistence` by `maxDim` (default 1).

## Flag complexes and nerves

The builders differ in how a simplex enters, and the difference decides what the diagram is a diagram of.

- A **flag** (Rips-type) complex contains a simplex as soon as all its edges are present; its value is the largest of its edges' values. The Rips complex, the [Rips-type ellipsoid complex](/guides/ellipsoid-complexes/) and the [wing complex](/guides/wing-complex/) are flag complexes. They are not nerves of the growing shapes, and no nerve lemma relates their homology to the union of the shapes.
- A **nerve** contains a simplex when its shapes have a common point. The Čech complex (balls, valued by the radius of the smallest enclosing ball), the [ellipsoidal Čech complex](/guides/ellipsoid-complexes/) (ellipsoids), the [coupled alpha complex](/guides/coupled-alpha/) (closed balls cut by each colour's own Voronoi cells) and the [box filtration](/guides/box-filtration/) (axis-aligned boxes) are nerves of convex sets, so by the nerve lemma each has the homotopy type of the union of its shapes at every scale. For boxes the nerve is also the flag complex, by Helly's theorem for boxes.
- The [k-fold cover complex](/guides/k-fold-cover/) is the order-k Delaunay mosaic filtered by the squared radius function: by the "Almost Nerve" lemma [@edelsbrunner-and-osang-2018] its sublevel sets are homotopy equivalent to the k-fold cover at every radius, compatibly with the inclusions. `k = 1` is the alpha complex.
- The Delaunay–Čech and alpha complexes live on the Delaunay (regular) triangulation. For a finite point set in general position the Čech, Delaunay–Čech and alpha filtrations have homotopy-equivalent sublevel sets, compatibly with the inclusions, so the same persistence diagram up to the scale: alpha values are the squares of the radii [@bauer-and-edelsbrunner-2017]. The latter two get it from far fewer simplices.

## Bars one ulp long

Values are computed in double precision. On symmetric input (a crystal lattice, a regular grid, an image with tied values) lengths that are equal in exact geometry come out one or two ulps apart after rounding, and the diagram holds bars about `1e-16` long: a cycle created at one rounding of a length and filled at the next. They are real pairs of the filtration as computed, and GUDHI reports them too, but they are rounding artifacts of the data.

Every function that returns a diagram (`persistence`, `ripsPersistence`, `cubicalPersistence`, `zigzagPersistence` and each builder's `…Persistence`) takes `minPersistence`, GUDHI's `min_persistence`: a finite pair is kept only when `death − birth > minPersistence`; essential pairs are always kept. The default 0 changes nothing. The representatives of `ripsPersistence` and the cycles of `volumeOptimalCycles` (which takes the option too) lose exactly the entries of the pairs left out. A threshold far above an ulp of the values and far below any bar that matters, such as `minPersistence: 1e-12` for lattice data at unit scale, removes the artifacts; scale it with the data. `zigzagPersistence` measures the bars on the operations' values when they have values, and in operations otherwise. `vineyard` takes `minPersistence` too, on whole vines: a vine is left out when `death − birth` is at most `minPersistence` at every knot.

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

## Coefficient fields

`coeff` is the prime p of the coefficient field Z/p: any prime from 2 to 2147483647 (2^31 − 1), default 2; anything else is a `RangeError` (`coeff must be a prime from 2 to 2147483647, got …`). The bound is where the engines stay exact: a sum of two elements stays below 2^32, a product is taken in 64 bits, an inverse comes from a table below 2^16 and from Fermat's a^(p − 2) above, and 2^31 − 1, a prime, is the largest integer a 32-bit `int` argument of the module carries.

Zigzag persistence is over Z/2 only. 2D cubical diagrams and H0 and H2 of volumes are the same over every field. The [commutative-ladder](/guides/commutative-ladders/) module computes over GF(p).

The real projective plane is where the field shows: over Z/2 it has a loop and a void, over any odd prime neither.

```js
import { load, flatten, persistence, bettiNumbers } from '@topolab/tda';

await load();

// The 6-vertex triangulation of RP²: vertices at 0, all 15 edges at 1, 10 triangles at 2.
const triangles = [[0, 1, 2], [0, 2, 3], [0, 3, 4], [0, 4, 5], [0, 5, 1], [1, 2, 4], [2, 3, 5], [3, 4, 1], [4, 5, 2], [5, 1, 3]];
const simplices = [];
for (let v = 0; v < 6; v++) simplices.push({ vertices: [v], filtration: 0 });
for (let a = 0; a < 6; a++) for (let b = a + 1; b < 6; b++) simplices.push({ vertices: [a, b], filtration: 1 });
for (const t of triangles) simplices.push({ vertices: t, filtration: 2 });
const rp2 = flatten(simplices);

console.log(Array.from(bettiNumbers(persistence(rp2, { coeff: 2 }), 2)));          // [1, 1, 1]
console.log(Array.from(bettiNumbers(persistence(rp2, { coeff: 3 }), 2)));          // [1, 0, 0]
console.log(Array.from(bettiNumbers(persistence(rp2, { coeff: 2147483647 }), 2))); // [1, 0, 0]
```
