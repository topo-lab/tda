---
title: k-fold cover
description: Multicover persistence at a fixed k, exactly, from the order-k Delaunay mosaic of points in three dimensions.
---

## What is computed

`kFoldCoverComplex` builds the k-fold cover complex of unweighted points in three dimensions: the order-k Delaunay mosaic filtered by the squared radius function (scale `'squaredRadius'`, cutoff `maxSquaredRadius`). `kFoldCoverPersistence` builds and reduces it in one call, with homology up to `maxSimplexDim`.

**The result is exact.** The sublevel sets of this filtration are homotopy equivalent to the k-fold cover `Cover_k(X, r) = {x : |B(x, r) ∩ X| ≥ k}` at every radius, and the equivalence commutes with the inclusions: the "Almost Nerve" lemma of Edelsbrunner and Osang, *The Multi-cover Persistence of Euclidean Balls*, SoCG 2018 (LIPIcs 99:34; journal version Discrete Comput. Geom. 65 (2021) 1296–1313; [References](/references/#edelsbrunner-and-osang-2018)). So the persistence of this filtration is multicover persistence, not an approximation, and carries no `(1 + ε)` factor. `k = 1` is the ordinary [alpha complex](/guides/alpha-complex/).

The naive "k-wise Čech complex" is not a model for `Cover_k`: k-wise ball intersections need not be contractible, so their nerve is not a nerve. The correct model is the order-k Delaunay mosaic, built level by level from a single order-1 weighted Delaunay triangulation per level (Edelsbrunner and Osang, *A Simple Algorithm for Higher-order Delaunay Mosaics and Alpha Shapes*, arXiv:2011.03617, Algorithm 1; [References](/references/#edelsbrunner-and-osang-higher-order-delaunay-mosaics)) over the package's exact 3D regular triangulation: no CGAL, no 4-dimensional triangulation. Level sites use exact subset sums and exact lifted heights, and expansion predicates decide the signs the floating-point filters cannot certify. Filtration values keep the 2^-44 relative accuracy of the [numerical contracts](/concepts/numerical-contracts/).

:::note[Vertex ids index mosaicVertices]
Vertex ids in the result index into `mosaicVertices`, not into the points. A vertex of the order-k mosaic stands for a k-subset of the input, the k points nearest to its order-k Voronoi domain; `mosaicVertices[i]` is that sorted k-subset of input indices.
:::

## Example

```js
import { load, pointCloud, kFoldCoverComplex, kFoldCoverPersistence } from '@topolab/tda-wasm';

await load();

// 30 points in the unit cube from a fixed generator (Park–Miller), so the output is reproducible.
let seed = 1;
const random = () => (seed = (seed * 48271) % 2147483647) / 2147483647;
const points = pointCloud(Array.from({ length: 30 }, () => [random(), random(), random()]));

const cover = kFoldCoverComplex(points, { k: 2 });
console.log(cover.mosaicVertices.length);         // 158
// Vertex 0 stands for input points 0 and 3.
console.log(cover.mosaicVertices[0]);             // [0, 3]
console.log(cover.filtrations.length);            // 3439
console.log(cover.diagnostics.intervalAnomalies); // 0

const D = kFoldCoverPersistence(points, { k: 2, coeff: 3 });
console.log(D.pairs.map((p) => p.length / 2));    // [65, 98, 38, 0]
```

## Input

- **Unweighted points only.** The level-by-level construction rests on Theorem 5 of arXiv:2011.03617, which does not hold for weighted points.
- **Three dimensions only** (`d = 3`), and the input must have full 3D affine rank: coplanar, collinear and coincident clouds are refused instead of degrading.
- **At least `k + 3` points.**
- **No repeated points**: duplicates are refused by name, and so is exactly cospherical input that makes two order-k sites coincide. An integer grid or an unjittered close packing does that from `k = 2` on, so jitter lattices.

The mosaic is a pure function of the input, reproducible bit for bit, cospherical input included: the per-level weighted Delaunay triangulations use exact predicates, with ties broken by a symbolic perturbation of fixed priority.

## The mosaic

Generically the mosaic is not simplicial for k ≥ 2 in 3D: generation-2 cells are octahedra. Each is split along a main diagonal, the new simplices carrying the cell's own radius, so every sublevel set is a subdivision of the mosaic's rather than a different space.

## Diagnostics

`diagnostics` (type `KFoldCoverDiagnostics`):

| Field | Meaning |
|---|---|
| `mosaicCells` | Cells of the order-k mosaic before octahedra are split into tetrahedra. |
| `octahedra` | Non-simplicial (generation-2) cells that had to be split. |
| `topRhomboids` | 4-rhomboids discovered by the level sweep (or by the exact enumeration, see `usedExactFallback`). |
| `clampedCells` | Mosaic cells (vertices included) whose squared radius came out as `Infinity` from overflow or dependent support, counted over all radii, including cells removed by a cutoff. Finite radii are never clipped. |
| `exactSignFallbacks` | Orientation tests that needed exact arithmetic to decide their sign. |
| `intervalAnomalies` | Must be 0; anything else means the rhomboid face poset came out incomplete, which cannot happen for input in general position. |
| `usedExactFallback` | `true` when the level sweep could not be certified and the top rhomboids were found by the exact O(n^5) enumeration instead (a cloud on one sphere to within about 1e-10): the exact result, only slower. Above 128 points the call throws rather than run the exact path. |
| `squaredRadiusBound` | The historical clipping threshold, 4 · (bounding-box diagonal)²; informational only. |

## Cost

Cost grows quickly with k. Measured on a jittered FCC packing of 512 spheres at k = 4: 19,418 mosaic vertices and 414,941 simplices, built in 1.4 s natively at `-O2`. Bounding `maxSquaredRadius` is the usual way to keep a browser call cheap.

Largest successful `kFoldCoverPersistence` call, points uniform in the unit cube, `k` 2, no cutoff, `maxSimplexDim` 2, coeff 2, on an Apple M2 Ultra: 65,536 points in Node 24, Chrome and WebKit; 131,072 timed out at 60 s. The conditions are on [Limits, errors and memory](/concepts/limits-errors-memory/).

## Options

| Option | Functions | Type | Default | Meaning |
|---|---|---|---|---|
| `k` | both | `number` | required | The cover multiplicity, a positive integer (at least `k + 3` points are needed). |
| `maxSquaredRadius` | both | `number` | `Infinity` | Drop the simplices valued above this squared radius, positive (`Infinity` keeps all). |
| `maxSimplexDim` | both | `number` | 3 | Largest simplex dimension, a non-negative integer; 3 is the mosaic's own dimension. |
| `coeff` | `kFoldCoverPersistence` | `number` | 2 | The prime `p` of the field `Z/p`, from 2 to 2^31 − 1. |
| `complex` | `kFoldCoverPersistence` | `boolean` | `false` | Also return the complex, as `kFoldCoverComplex` returns it, `mosaicVertices` and `diagnostics` included. |
| `minPersistence` | `kFoldCoverPersistence` | `number` | 0 | Leave out the finite pairs with `death − birth <= minPersistence`; essential pairs are always kept. |

## See also

- [Filtrations and scales](/concepts/filtrations-and-scales/): squared radii.
- [Numerical contracts](/concepts/numerical-contracts/): the accuracy of alpha and k-fold values.
- [API reference](/api/js/): `kFoldCoverComplex`, `kFoldCoverPersistence`, `KFoldCoverComplex`, `KFoldCoverComplexOptions`, `KFoldCoverPersistenceOptions`, `KFoldCoverDiagnostics`.
