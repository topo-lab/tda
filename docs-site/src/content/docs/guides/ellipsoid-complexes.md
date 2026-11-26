---
title: Ellipsoid complexes
description: The Rips-type ellipsoid complex, a flag complex on the edge-length scale, and the ellipsoidal Čech complex, a nerve on the radius scale.
---

## Two complexes on the same ellipsoids

Each point of a cloud in two or three dimensions gets an anisotropic ellipsoid, centred at the point and oriented by a local PCA frame, and the ellipsoids grow with one scale parameter. Two complexes are built on them, with the same fitting and the same `neighbors` and `axes` options:

| | `ellipsoidRipsComplex` | `ellipsoidCechComplex` |
|---|---|---|
| Paper | Canova, Kališnik, Moser, Rieck, Žegarac, [arXiv:2408.11450](/references/#canova-et-al) | Giunti, Hill, Ye, [arXiv:2606.01548](/references/#giunti-hill-and-ye) |
| A simplex enters when | its edges have entered: an edge when two ellipsoids first touch, higher simplices by flag expansion | the ellipsoids of **all** its vertices share a common point |
| Kind | **flag complex**, not a nerve; no nerve lemma applies | **nerve** of a good cover |
| Value | twice the birth radius, scale `'edgeLength'` | the radius, scale `'radius'` |
| Cutoff | `maxEdgeLength` | `maxRadius` |
| `axes: 1` (balls) reproduces | `ripsComplex` | `cechComplex` |

The Rips-type complex is a flag complex because the paper builds one and says so (Def. 2.2). The paper's §2.1 considers the Čech-like nerve variant and rejects it as computationally too expensive; the package implements that variant separately as `ellipsoidCechComplex`.

The ellipsoidal Čech complex is a nerve: at every radius the sets are ellipsoids, hence convex; an intersection of convex sets is convex, so every subfamily intersection is empty or contractible; the cover is good and the nerve lemma applies; growing the radius induces the inclusions of covers and of nerves. So its persistence is the persistence of the growing union of ellipsoids, a guarantee the flag complex does not have, because pairwise intersection does not imply a common point.

## Rips-type

Values are twice the birth radius, on the Rips scale, which matches the reference implementation's own radius-to-Rips conversion. At value `f`, ellipsoid `i` has semi-axes `(f / 2) · semiAxes` along its frame.

```js
import { load, pointCloud, ellipsoidRipsComplex, ellipsoidRipsPersistence, ellipsoids } from '@topolab/tda';

await load();

// Twelve points on an ellipse with semi-axes 2 and 1.
const rows = [];
for (let i = 0; i < 12; i++) rows.push([2 * Math.cos((2 * Math.PI * i) / 12), Math.sin((2 * Math.PI * i) / 12)]);
const points = pointCloud(rows);
const opts = { neighbors: 4, axes: 2, maxSimplexDim: 2 };

console.log(ellipsoidRipsComplex(points, opts).filtrations.length); // 298
const D = ellipsoidRipsPersistence(points, opts);
console.log(Array.from(D.pairs[1]));            // [1.0488458657711395, 3.683663570172871]

// The fitted ellipsoids, for drawing: at value f, ellipsoid i has semi-axes (f / 2) · semiAxes along frame.
const [first] = ellipsoids(points, { neighbors: 4, axes: 2 });
console.log(first.center, first.semiAxes);      // [2, 0], [1, 0.5]
```

Without `maxEdgeLength` every pair of ellipsoids eventually touches, so the proximity graph is complete and flag expansion enumerates all C(n, 3) triples, as the Rips builder does for the same reason. A cutoff both keeps the graph sparse and lets the pruning bound skip pairs before the solver runs.

## Čech (a nerve)

Values are the radius, the scale of every Čech complex: half the value the Rips-type builder gives a simplex. At value `r`, ellipsoid `i` has semi-axes `r · semiAxes`.

```js
import { load, pointCloud, ellipsoidCechComplex, ellipsoidCechPersistence, ellipsoidRipsPersistence } from '@topolab/tda';

await load();

const rows = [];
for (let i = 0; i < 12; i++) rows.push([2 * Math.cos((2 * Math.PI * i) / 12), Math.sin((2 * Math.PI * i) / 12)]);
const points = pointCloud(rows);
const opts = { neighbors: 4, axes: 2, maxSimplexDim: 2, maxRadius: 3 };

console.log(ellipsoidCechComplex(points, opts).filtrations.length); // 235

// The longest bar of one dimension's pairs.
const longest = (p) => {
  let best = 0;
  for (let i = 2; i < p.length; i += 2) if (p[i + 1] - p[i] > p[best + 1] - p[best]) best = i;
  return [p[best], p[best + 1]];
};
const nerve = ellipsoidCechPersistence(points, opts);
const flag = ellipsoidRipsPersistence(points, { neighbors: 4, axes: 2, maxSimplexDim: 2 });
console.log(longest(nerve.pairs[1]));           // [0.5244229328855697, 2.0972579239888924]
// The same loop in the flag complex, on the edge-length scale: created at twice the radius, destroyed at 3.68 (radius 1.84).
console.log(longest(flag.pairs[1]));            // [1.0488458657711395, 3.683663570172871]
console.log(nerve.pairs[1].length / 2, flag.pairs[1].length / 2); // 40, 1
```

What can be checked, and what the package's test suite checks:

- **`axes: 1` reproduces `cechComplex`.** With isotropic ellipsoids the minimal intersection radius of a family is the minimum enclosing ball radius of its centres, so the two builders agree simplex for simplex (measured to 1.8e-16 in 2D and 3.0e-16 in 3D).
- **The nerve is a subcomplex of the flag complex, never the reverse**, and each shared simplex enters no earlier in it, on a common scale. The 1-skeletons agree bit for bit: an edge's radius here is half its Rips-type value, because the minimal intersection radius of a pair is the pairwise touch radius.

What the difference buys depends on the cloud. On a 60-point noisy circle (`neighbors: 8`, `axes: 2`) the H1 loop is created at the same scale in both (radius 0.139, edge length 0.278) and is destroyed at radius 1.792 in the nerve against edge length 2.459 (radius 1.229) in the flag complex: a length (death − birth) of 1.653 against 1.090 on the radius scale. Over all 34,220 triangles the nerve/flag birth ratio on a common scale has median 1.000000, p99 1.3428 and maximum 1.5219. On an ellipse fixture the same comparison gains only 1.2%.

### Short bars in the nerve

The nerve's H1 holds short bars, 39 in the example above (relative lengths 1e-8 to 4e-3): where three ellipses meet pairwise before all three share a point, the triangle enters after its edges, and the cycle of those edges persists in between. The flag complex, which adds the triangle with its last edge, has none. On other input such a bar can be a few ulps long, where a triangle's radius equals its edges' to within the solver's certified relative tolerance (1e-10). `minPersistence` leaves out the finite bars no longer than its threshold.

### Birth radii

Birth times come from a solver with a **two-sided certificate**: any point bounds the radius above (it is a common point at that radius), and any weight vector in the probability simplex bounds it below through convex duality. Both bounds are valid at every iterate, so the enclosure is correct whatever the iteration does, and the tolerance is a certified relative error.

### Cost

Without `maxRadius` every family eventually shares a point, so the complex is the same set of simplices as the uncapped flag complex, and every triple costs a solve rather than a maximum of three numbers (measured on 60 points with a full 2-skeleton: 94–115 ms against 40–46 ms). Pass a cutoff.

The ellipsoidal Čech complex holds at most 2^25 (33,554,432) simplices; past that the call is refused with a `RangeError` whose message starts with `input too large:`, while the complex is built. Without `maxRadius`, or with one so large that the centroid of the points lies in every ellipsoid at that radius, the complex is every set of at most `maxSimplexDim` + 1 points, so that count is checked before anything is solved: 30 points up to `maxSimplexDim` 15, or 100 up to 6, are refused at once. The Rips-type complex has the flag complexes' limit, also 2^25 simplices. Without `maxEdgeLength`, or with one that the centroid reaches (every pair is then an edge), the count of every set of points is checked before any pair is solved, so 12,000 points at `maxSimplexDim` 1 are refused at once. Otherwise, when the vertices and edges alone exceed the limit, the pairs stop at the first edge past it; when only the higher cliques do, they are refused while they are enumerated.

## Fitting the ellipsoids

- `neighbors` is the local PCA neighbourhood size `k`, an integer `>= 2`, counting the point itself and clamped to the number of points.
- `axes` is either a ratio `q >= 1` (the leading `d − 1` semi-axes have length 1, the normal one `1/q`) or `'pca'`, the semi-axes from the normalized local singular values with a 1e-4 floor (the paper's Appendix 8.1). The paper reports `'pca'` performing slightly worse than a fixed ratio (Appendix 8.1, Fig. 14); `k = 17`, `q = 2` are its best reported classification settings (§8.2).

`ellipsoids(points, { neighbors, axes })` returns the fitted ellipsoids, the same fit both complexes use, so a drawing matches the complex. Each `EllipsoidGeometry` is:

| Field | Meaning |
|---|---|
| `center` | The input point itself, not the neighbourhood mean. |
| `frame` | Orthonormal local frame, one row per principal axis, in descending order of local variance; `frame[0]` is the dominant (tangent) direction. |
| `semiAxes` | The semi-axes at unit scale: descending, `semiAxes[0] === 1`. |

## Options

The points have `d = 2` or `d = 3` and are at least 2.

| Option | Functions | Type | Default | Meaning |
|---|---|---|---|---|
| `neighbors` | all | `number` | required | The local PCA neighbourhood size, an integer `>= 2`. |
| `axes` | all | `number` or `'pca'` | required | A ratio `>= 1`, or `'pca'`. |
| `maxEdgeLength` | `ellipsoidRips…` | `number` | `Infinity` | Drop the simplices valued above this edge length, positive. |
| `maxRadius` | `ellipsoidCech…` | `number` | `Infinity` | Drop the simplices valued above this radius, positive. Without one every triple reaches the solver, so pass one. |
| `maxSimplexDim` | complexes and persistence | `number` | 2 | Largest simplex dimension, a non-negative integer. |
| `coeff` | `…Persistence` | `number` | 2 | The prime `p` of the field `Z/p`, from 2 to 2^31 − 1. |
| `complex` | `…Persistence` | `boolean` | `false` | Also return the complex, as the builder returns it. |
| `minPersistence` | `…Persistence` | `number` | 0 | Leave out the finite pairs with `death − birth <= minPersistence`; essential pairs are always kept. |

Each `…Persistence` function computes homology up to `maxSimplexDim`.

## See also

- [Filtrations and scales](/concepts/filtrations-and-scales/): flag complexes and nerves, edge lengths and radii.
- [Wing complex](/guides/wing-complex/), another flag complex of anisotropic shapes, and [Box filtration](/guides/box-filtration/), a nerve.
- [API reference](/api/js/): `ellipsoids`, `ellipsoidRipsComplex`, `ellipsoidRipsPersistence`, `ellipsoidCechComplex`, `ellipsoidCechPersistence`, `EllipsoidOptions`, `EllipsoidAxes`, `EllipsoidGeometry`.
