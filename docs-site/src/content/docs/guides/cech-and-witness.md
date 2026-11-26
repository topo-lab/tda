---
title: Čech and witness complexes
description: The full Čech complex, the Delaunay–Čech complex that has its diagram, cechPersistence, and the relaxed weak witness complex.
---

## Čech and Delaunay–Čech

`cechComplex` is the full Čech complex of a point cloud (at least 2 points): every vertex set whose smallest enclosing ball has radius `<= maxRadius`, up to `maxSimplexDim`, valued by that radius (exact geometry; scale `'radius'`, cutoff `maxRadius`). It is a **nerve**, and it grows combinatorially with the radius and `maxSimplexDim`: every set of points within a ball of radius `maxRadius` is a simplex.

`delaunayCechComplex` takes points in dimension 1, 2 or 3: every face of the Delaunay triangulation, valued by the radius of the smallest ball enclosing its vertices. For a simplex of both complexes that is the value `cechComplex` gives it, bit for bit. Its diagram is the Čech diagram, from a far smaller complex: for a finite point set in general position the Čech, Delaunay–Čech and alpha filtrations have homotopy-equivalent sublevel sets, compatibly with the inclusions ([Bauer and Edelsbrunner 2017](/references/#bauer-and-edelsbrunner-2017)). It has at most the faces of one triangulation, so it stays small where the full Čech complex grows combinatorially.

`cechPersistence` builds and reduces in one call. For points in dimension 1 to 3 it computes on the Delaunay–Čech complex; above dimension 3 on the full Čech complex.

:::caution[For a Čech diagram, call cechPersistence]
Do not build `cechComplex` and pass it to `persistence` for a diagram. `cechComplex` is the full Čech complex and grows combinatorially; `cechPersistence` gives the same diagram from the Delaunay–Čech complex for points in dimension 1 to 3, and is the call that fits in memory.
:::

```js
import { load, pointCloud, cechComplex, cechPersistence, delaunayCechComplex, persistence } from '@topolab/tda';

await load();

const rows = [];
for (let i = 0; i < 8; i++) rows.push([Math.cos((2 * Math.PI * i) / 8), Math.sin((2 * Math.PI * i) / 8)]);
const points = pointCloud(rows);

const D = cechPersistence(points, { maxRadius: Infinity, maxSimplexDim: 2 });
console.log(D.scale);                           // 'radius'
console.log(Array.from(D.pairs[1]));            // [0.3826834323650899, 1]

const full = cechComplex(points, { maxRadius: Infinity, maxSimplexDim: 2 });
const dc = delaunayCechComplex(points, { maxRadius: Infinity });
console.log(full.filtrations.length, dc.filtrations.length); // 92, 27
console.log(Array.from(persistence(full).pairs[1])); // [0.3826834323650899, 1]
```

The H1 birth is half the Rips birth of the same points (`2 sin(π/8)` on the edge-length scale; see the [Rips guide](/guides/rips-complex/)): an edge enters at half its length, and `sin(π/8)` is half a side. The death is not half the Rips death (`2 sin(3π/8)`, half of it 0.924…): the loop is filled at 1, the radius of the circle the points lie on, when the balls first cover its centre.

### Values and ties

These points lie on one circle up to rounding: every triangle that is not obtuse has exact radius 1, its circumradius, and both complexes value those triangles at 1; an obtuse triangle takes half its longest side. A value is within 2^-44 of its exact radius, and within an ulp of it in the common case ([Numerical contracts](/concepts/numerical-contracts/)). On input in general position the two diagrams agree bit for bit below `maxSimplexDim`; on input whose ties are not exact in double precision (grids at 0.1 spacing, points on a circle) they agree to within a few ulps.

Where the input's ties are not exact in double precision, rounding can put a face a few ulps above a coface; the full Čech builder then raises such a coface to its faces' values (a face is never lowered), so its output is a filtration `persistence` accepts.

Repeated points keep their first copy. Degenerate input (lattices, cospherical, collinear, coplanar and repeated points) is triangulated by exact predicates with a symbolic perturbation of fixed priority, so the Delaunay–Čech complex is a pure function of the input. `delaunayCechComplex` takes the same opt-in `flatTolerance` as the alpha complex (see [Alpha complex](/guides/alpha-complex/#clouds-that-are-flat-up-to-rounding)).

### Truncation

In dimension `maxSimplexDim` itself a truncated full Čech complex has classes only the truncation creates (cycles the missing simplices would fill), and `cechPersistence` reports them: set `maxSimplexDim` at least one above the homology dimension you need. It reports nothing in dimensions at or above the dimension of the points, where the Čech diagram is empty. With `complex: true` it returns the Delaunay–Čech complex for points in dimension 1 to 3; for the full complex call `cechComplex`.

### Options

| Option | Functions | Type | Default | Meaning |
|---|---|---|---|---|
| `maxRadius` | all three | `number` | required | Largest enclosing-ball radius kept, positive (`Infinity` allowed; for `delaunayCechComplex`, `Infinity` keeps the whole triangulation). |
| `maxSimplexDim` | all three | `number` | 3 | Largest simplex dimension, a non-negative integer. The triangulation has none above the point dimension. |
| `flatTolerance` | `delaunayCechComplex` | `number` | off | Opt-in flattening, a finite number `>= 0`. |
| `coeff` | `cechPersistence` | `number` | 2 | The prime `p` of the field `Z/p`, from 2 to 2^31 − 1. |
| `complex` | `cechPersistence` | `boolean` | `false` | Also return the complex computed on. |
| `minPersistence` | `cechPersistence` | `number` | 0 | Leave out the finite pairs with `death − birth <= minPersistence`; essential pairs are always kept. |

### Limits

Largest successful calls, measured on an Apple M2 Ultra; the conditions are on [Limits, errors and memory](/concepts/limits-errors-memory/). There is no `delaunayCechPersistence` export: in dimension 2 and 3 these calls are the Delaunay–Čech persistence.

| `cechPersistence`, `maxRadius: Infinity`, coeff 2 | Node 24 | Chrome | WebKit | Next size tried |
|---|---:|---:|---:|---|
| points uniform in the unit square, `maxSimplexDim` 1 | 4,194,304 | 4,194,304 | 4,194,304 | 8,388,608: `TOO_LARGE` |
| points uniform in the unit cube, `maxSimplexDim` 3 | 1,048,576 | 1,048,576 | 1,048,576 | 2,097,152: `TOO_LARGE` |

## Witness complex

`witnessComplex` builds the Euclidean **weak** (relaxed) witness complex, written from the definitions of de Silva and Carlsson ([2004](/references/#de-silva-and-carlsson-2004)), relaxed as by [Boissonnat, Guibas and Oudot (2009)](/references/#boissonnat-guibas-and-oudot-2009), on squared distances: a set of landmarks is a simplex at the smallest `a <= maxSquaredRelaxation` at which it and its faces are a-witnessed, a witness w a-witnessing it when its squared distance to the farthest of them is at most `a` more than its squared distance to the nearest other landmark. Values are squared relaxations (scale `'squaredRelaxation'`, cutoff `maxSquaredRelaxation`). These are the semantics of GUDHI's `Euclidean_witness_complex`: the same complex wherever the landmarks agree. The strong witness complex is not implemented.

Landmarks are chosen from the input points by deterministic farthest-point sampling ([Gonzalez 1985](/references/#gonzalez-1985)): the greedy permutation from the fixed starting index 0, an exact tie going to the smallest index, so the same input always gives the same landmarks. Vertex ids in the result index the landmarks in selection order, **not** the input points. Nearest landmarks come from a kd-tree (2D and 3D, more than 64 landmarks) or a scan of all landmarks (otherwise).

```js
import { load, pointCloud, witnessComplex, persistence } from '@topolab/tda';

await load();

// 40 witnesses on the unit circle, 10 of them chosen as landmarks.
const rows = [];
for (let i = 0; i < 40; i++) rows.push([Math.cos((2 * Math.PI * i) / 40), Math.sin((2 * Math.PI * i) / 40)]);
const complex = witnessComplex(pointCloud(rows), { landmarks: 10, maxSquaredRelaxation: 2, maxSimplexDim: 2 });
console.log(complex.filtrations.length);        // 141
console.log(Array.from(persistence(complex).pairs[1])); // [0, 1.9309029188303568]
```

There is no `witnessPersistence`: pass the complex to `persistence`.

### Options

| Option | Type | Default | Meaning |
|---|---|---|---|
| `landmarks` | `number` | required | The number of landmarks, chosen by farthest-point sampling, a positive integer. |
| `maxSquaredRelaxation` | `number` | required | The largest relaxation `a` (a squared length), non-negative. |
| `maxSimplexDim` | `number` | 3 | Largest simplex dimension, a non-negative integer. |

### Limits

The complex holds at most 2^25 (33,554,432) simplices; past that the call is refused with a `RangeError` whose message starts with `input too large:`. A relaxation of at least twice the squared diagonal of the points' bounding box (`Infinity` included) witnesses every set of landmarks, so the complex is the whole skeleton of up to `maxSimplexDim + 1` landmarks; when that skeleton is over the limit (300 landmarks at the default `maxSimplexDim` of 3 give 335,291,425 simplices), the call is refused at once. The work also grows with the number of witnesses times the number of candidate simplices each one witnesses.

Witnesses uniform in the unit cube, landmarks `max(4, min(n, round(sqrt(n))))`, `maxSquaredRelaxation` 0.05, `maxSimplexDim` 1: 1,048,576 witnesses in Node 24, Chrome and WebKit; 2,097,152 timed out at 60 s.

## See also

- [Filtrations and scales](/concepts/filtrations-and-scales/): radius, squared radius and edge length; flag complexes against nerves.
- [Alpha complex](/guides/alpha-complex/): the same triangulation, valued by squared radii.
- [Ellipsoid complexes](/guides/ellipsoid-complexes/): `axes: 1` in `ellipsoidCechComplex` reproduces `cechComplex`.
- [API reference](/api/js/): `cechComplex`, `delaunayCechComplex`, `cechPersistence`, `witnessComplex` and their options.
