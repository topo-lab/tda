---
title: Wing complex
description: The curvature-adaptive wing complex of a planar point cloud, a flag complex on the wing scale ε.
---

## What is computed

`wingComplex` builds the curvature-adaptive wing complex of a planar point cloud, written from Weng and Zhao, *Persistent homology via curvature-adaptive wing complexes*, AIMS Mathematics 11(1):785–809, 2026 ([References](/references/#weng-and-zhao-2026)); `wingPersistence` builds and reduces it in one call, with homology up to `maxSimplexDim`. The authors' code is in an unreleased fork, so there is no reference implementation to compare against.

Each point carries a wing, a concave hexagon set by the point's unit normal, the spine ratio `q` and the wing angle `θ`, which grows with the scale ε. The complex is the **flag complex (Rips-type) of pairwise wing intersection**, not a nerve: pair births are analytic, and the 1-skeleton is expanded to a flag complex. Values are on the wing scale ε (scale `'epsilon'`, cutoff `maxEpsilon`). **2D only**: the points have `d = 2` and are at least 2.

## Example

```js
import { load, pointCloud, wingComplex, wingPersistence, wings } from '@topolab/tda-wasm';

await load();

const rows = [];
for (let i = 0; i < 12; i++) rows.push([2 * Math.cos((2 * Math.PI * i) / 12), Math.sin((2 * Math.PI * i) / 12)]);
const points = pointCloud(rows);
const opts = { q: 1 / 3, theta: Math.PI / 2, normals: 6, maxSimplexDim: 2 };

const D = wingPersistence(points, opts);
console.log(Array.from(D.pairs[1]));            // [0.4978348882278572, 1.7709895316715234]

// The wings the complex was built from, for drawing: at scale eps, wing i is the hexagon point + eps · outline[v].
const w = wings(points, { q: 1 / 3, theta: Math.PI / 2, normals: 6 });
console.log(w[0].normalSource, w[0].point);     // 'osculating', [2, 0]

// Fed back as normals, the estimated normals reproduce the complex bit for bit.
const a = wingComplex(points, opts);
const b = wingComplex(points, { ...opts, normals: w.flatMap((x) => x.normal) });
console.log(a.filtrations.every((f, i) => Object.is(f, b.filtrations[i])) && a.vertices.every((v, i) => v === b.vertices[i])); // true
```

## Normals

`normals` is either a neighbour count `k >= 2`, from which the builder estimates unit normals by an osculating-circle fit on the `k` nearest neighbours (Eq. 3.1 of the paper), or the unit normals themselves, `[x0, y0, x1, y1, …]`, two finite coordinates per point.

A wing is defined by its normal, so re-estimating normals in a renderer produces a different wing than the one whose birth is on the barcode. `wings` returns the builder's own: feeding `w.flatMap((x) => x.normal)` back in as `normals` reproduces the complex bit for bit, as the example shows.

The k nearest neighbours of a point are the k smallest (squared distance, index) pairs: among neighbours at the same distance the lower indices win. `normalSource` (type `WingNormalSource`) says where each normal came from:

| `normalSource` | Meaning |
|---|---|
| `'supplied'` | The caller's, normalised. |
| `'osculating'` | An osculating-circle fit on the k nearest neighbours. |
| `'tangent'` | The fit was singular or its radius exceeded 1e6 times the local kNN scale, so the 90° rotation of the PCA tangent pointing away from the neighbourhood centroid was used. |
| `'isolated'` | No neighbours: `+e_x`. |

`curvatureRadius / neighborhoodScale` is the ratio that clamp tests, so you can see how close a point came to the fallback.

:::caution[Estimated normals]
The paper uses exact second-derivative normals and does not address the failure modes of estimated ones. At an inflection the osculating centre jumps sides and the normal flips, noise can reverse a wing outright, and `k` has to sit between the noise scale and the feature scale. A wing drawn from an estimated normal is exactly as trustworthy as the birth that normal produced.
:::

## Drawing the wings

`wings(points, { q, theta, normals })` returns one `WingGeometry` per point:

| Field | Meaning |
|---|---|
| `point` | The sample point, copied through. |
| `normal` | The unit normal α (Eq. 3.1) the wing was built from. |
| `normalSource` | Where `normal` came from (above). |
| `curvatureRadius` | Radius of the fitted osculating circle, `1/abs(κ)`; `Infinity` for supplied normals or a singular fit. |
| `neighborhoodScale` | Mean distance to the k nearest neighbours, the scale the curvature clamp compares against; `Infinity` for supplied normals. |
| `outline` | The wing polygon at unit scale: six offsets from `point`, in the order A, B, C, D, C′, B′ (the concave hexagon of the paper's Eqs. 3.2–3.4). At scale ε vertex `v` is `point[c] + ε · outline[v][c]`. |

## Options

| Option | Functions | Type | Default | Meaning |
|---|---|---|---|---|
| `q` | all | `number` | required | The spine ratio (spine half-length over wing length), in [0, 1]. |
| `theta` | all | `number` | required | The wing angle θ, in (0, π/2]. |
| `normals` | all | `number`, `Float64Array` or `number[]` | required | A neighbour count `>= 2`, or the unit normals `[x0, y0, x1, y1, …]`. |
| `maxEpsilon` | `wingComplex`, `wingPersistence` | `number` | `Infinity` | Drop the edges born above this ε, positive. |
| `maxSimplexDim` | `wingComplex`, `wingPersistence` | `number` | 3 | Largest simplex dimension, a non-negative integer. |
| `coeff` | `wingPersistence` | `number` | 2 | The prime `p` of the field `Z/p`, from 2 to 2^31 − 1. |
| `complex` | `wingPersistence` | `boolean` | `false` | Also return the complex, as `wingComplex` returns it. |
| `minPersistence` | `wingPersistence` | `number` | 0 | Leave out the finite pairs with `death − birth <= minPersistence`; essential pairs are always kept. |

## See also

- [Filtrations and scales](/concepts/filtrations-and-scales/): the `'epsilon'` scale; flag complexes and nerves.
- [Ellipsoid complexes](/guides/ellipsoid-complexes/): the other anisotropic flag complex, with a nerve counterpart.
- [API reference](/api/js/): `wings`, `wingComplex`, `wingPersistence`, `WingOptions`, `WingComplexOptions`, `WingGeometry`, `WingNormalSource`.
