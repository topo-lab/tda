---
title: Alpha complex
description: The weighted or unweighted alpha complex of points in three dimensions, valued by squared radii, and its persistence in one call.
---

## What is computed

`alphaComplex` builds the (weighted) alpha complex of a point cloud over its exact regular triangulation; `alphaPersistence` builds it and reduces it in one call, with homology up to dimension 3. Every simplex is valued by a **squared radius** (scale `'squaredRadius'`, cutoff `maxSquaredRadius`). The filtration function is the one GUDHI computes, Edelsbrunner's alpha filtration, reimplemented on the package's own exact triangulation without CGAL ([References](/references/#maria-boissonnat-glisse-and-yvinec-2014)). For a finite point set in general position the alpha, Čech and Delaunay–Čech filtrations have homotopy-equivalent sublevel sets, compatibly with the inclusions, so their diagrams are the same up to the scale (the radius against its square): an alpha value is the square of the Čech radius ([Bauer and Edelsbrunner 2017](/references/#bauer-and-edelsbrunner-2017)).

:::note[Points are three-dimensional]
Both functions take a point cloud with `d = 3`; any other `d` is a `RangeError` (`points.d must be 3, got 2`). Give a planar cloud as `(x, y, 0)`. Every cloud is built at its exact affine rank, so an exactly planar cloud is the planar alpha complex.
:::

## Unweighted

```js
import { load, pointCloud, alphaComplex, persistence, alphaPersistence, bettiNumbers } from '@topolab/tda-wasm';

await load();

// The four vertices of a regular tetrahedron with edges of length 2 sqrt(2).
const points = pointCloud([
  [1, 1, 1],
  [1, -1, -1],
  [-1, 1, -1],
  [-1, -1, 1]
]);

const complex = alphaComplex(points);           // { vertices, offsets, filtrations, scale }
console.log(complex.filtrations.length);        // 15
console.log(complex.scale);                     // 'squaredRadius'

const diagram = persistence(complex);           // { pairs, scale, coeff }
console.log(diagram.pairs.map((p) => p.length / 2)); // [4, 3, 1, 0]
// H2: the four triangles close a cavity at squared radius 8/3, the solid fills it at 3.
console.log(Array.from(diagram.pairs[2]));      // [2.6666666666666665, 3]
console.log(Array.from(bettiNumbers(diagram, 2.8))); // [1, 0, 1, 0]

// The same diagram in one call; the complex stays in WebAssembly.
console.log(Array.from(alphaPersistence(points).pairs[2])); // [2.6666666666666665, 3]
```

A planar cloud, given with `z = 0`. The four corners of the unit square: the sides enter at squared radius 0.25 (half the side, squared), and the loop they close is filled at 0.5, the squared circumradius. An unweighted vertex enters at minus its weight 0, which is `-0`.

```js
import { load, pointCloud, alphaPersistence } from '@topolab/tda-wasm';

await load();

const square = pointCloud([[0, 0, 0], [1, 0, 0], [1, 1, 0], [0, 1, 0]]);
console.log(alphaPersistence(square).pairs.map((p) => Array.from(p)));
// [[-0, 0.25, -0, 0.25, -0, 0.25, -0, Infinity], [0.25, 0.5], [], []]
```

## Weighted

`weights` gives one weight per point: a squared radius, finite and non-negative, the regular triangulation's weight and not a coordinate. A vertex enters at **minus its weight**, so values can be negative. Of the points at one position the heaviest is the vertex (the smallest index on a tie); the others are hidden, as are points whose power cell is empty.

```js
import { load, pointCloud, alphaComplex, alphaPersistence, bettiNumbers } from '@topolab/tda-wasm';

await load();

const points = pointCloud([[1, -1, -1], [-1, 1, -1], [-1, -1, 1], [1, 1, 1], [2, 2, 2]]);
const weights = [4, 4, 4, 4, 1];

const complex = alphaComplex(points, { weights });
console.log(complex.filtrations.length);        // 29
console.log(complex.filtrations[0]);            // -4

const D = alphaPersistence(points, { weights });
console.log(Array.from(bettiNumbers(D, -2)));   // [1, 3, 0, 0]
console.log(Array.from(D.pairs[2]));            // [-1.3333333333333333, -1]
```

## Cutoff

`maxSquaredRadius` drops the simplices valued above it. The filtration is monotone, so what is left is a closed complex. Without a cutoff, near-degenerate input can end with very large values for the last tetrahedra: genuine values, rarely wanted.

## Clouds that are flat up to rounding

Every cloud is built at its exact affine rank, so a cloud that is flat only up to rounding (points `o + s a + t b` with decimal `a`, `b`) is a 3D complex of very thin tetrahedra. `flatTolerance` (on `alphaComplex`, `alphaPersistence` and `delaunayCechComplex`; a finite number `>= 0`, default off) asks for the projection instead: a cloud of full exact rank whose least-squares line (tried first) or plane moves no point farther than `flatTolerance` times its extent (the largest distance from the centroid) is projected onto it, and the result carries `flattened: { rank, maxDistance }`, the dimension used and the largest distance a point moved.

The result is then the exact complex of the projected points (computed in double), not of the input, with the weights unchanged; exactly flat input is never changed. For unweighted input every radius-scale diagram is within bottleneck distance `maxDistance` of the input's; on alpha's squared radii a pair at radius r moves by at most `2 r maxDistance + maxDistance^2`. No such bound is claimed for weighted input. `flatTolerance: 1e-11` reproduces the flattening decisions of the versions before 2026-10-17, not their values.

## Options

`alphaComplex(points, opts?)` takes `AlphaComplexOptions`; `alphaPersistence(points, opts?)` takes `AlphaPersistenceOptions`, the same plus the three options every fused call has.

| Option | Type | Default | Meaning |
|---|---|---|---|
| `weights` | `Float64Array` or `number[]` | all 0 | The weight of each point, a squared radius (finite, non-negative). One per point. |
| `maxSquaredRadius` | `number` | `Infinity` | Drop the simplices valued above this squared radius; positive (`Infinity` keeps all). |
| `flatTolerance` | `number` | off | Opt-in flattening, a finite number `>= 0` (above). |
| `coeff` | `number` | 2 | `alphaPersistence` only. The prime `p` of the field `Z/p`, from 2 to 2^31 − 1. |
| `complex` | `boolean` | `false` | `alphaPersistence` only. Also return the complex, as `alphaComplex` returns it. |
| `minPersistence` | `number` | 0 | `alphaPersistence` only. Leave out the finite pairs with `death − birth <= minPersistence`; essential pairs are always kept. |

The diagram has one array per dimension from 0 to 3, empty arrays included. Within a dimension the finite pairs come in the order of their death simplex, then the essential classes in the order of their birth simplex.

## Limits

Largest successful calls, measured on an Apple M2 Ultra with the module's 4 GiB maximum; measurements, not guarantees. The full table and its conditions are on [Limits, errors and memory](/concepts/limits-errors-memory/).

| `alphaPersistence`, no cutoff, coeff 2 | Node 24 | Chrome | WebKit | Next size tried |
|---|---:|---:|---:|---|
| unweighted, points `(x, y, 0)` uniform in the unit square | 4,194,304 | 4,194,304 | 4,194,304 | 8,388,608: timeout at 60 s |
| weights uniform in [0, 0.01), points `(x, y, 0)` | 16,777,216 | 16,777,216 | 16,777,216 | 33,554,432: `TOO_LARGE` |
| unweighted, points uniform in the unit cube | 1,048,576 | 1,048,576 | 1,048,576 | 2,097,152: `TOO_LARGE` |
| weights uniform in [0, 0.01), points uniform in the unit cube | 8,388,608 | 8,388,608 | 8,388,608 | 16,777,216: `TOO_LARGE` |

## See also

- [Filtrations and scales](/concepts/filtrations-and-scales/): why an alpha value is the square of a Čech radius and half an edge length, squared.
- [Čech and witness](/guides/cech-and-witness/): the Delaunay–Čech complex, the same triangulation valued by enclosing-ball radii.
- [k-fold cover](/guides/k-fold-cover/): `k = 1` is the alpha complex.
- [Volume-optimal cycles](/guides/volume-optimal-cycles/), meaningful on alpha complexes.
- [API reference](/api/js/): `alphaComplex`, `alphaPersistence`, `AlphaComplexOptions`, `AlphaPersistenceOptions`, `Flattened`.
