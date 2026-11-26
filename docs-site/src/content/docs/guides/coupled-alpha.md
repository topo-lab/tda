---
title: Coupled alpha (2D)
description: The coupled alpha complex of a planar two-colour point cloud, whose colour-0 subcomplex is the survivors' alpha complex, so one call gives both rows of a commutative ladder.
---

## What is computed

`coupledAlphaComplex(points, { colors, maxSquaredRadius, maxSimplexDim })` builds the coupled alpha complex of a planar point cloud whose points are coloured 0 (survivors) or 1 (deleted). It is the nerve of the sets `B(p, r) ∩ Vor(p, points of p's colour)`: each point's closed ball cut by the Voronoi cell of its own colour. A simplex enters at the smallest squared radius at which its vertices' sets meet (scale `'squaredRadius'`). It follows Definition 3.1 and the radius function of §4.2, Eq. (7), of [Reani and Bobrowski 2021](/references/#reani-and-bobrowski-2021).

The builder is a bounded solver of the convex problem that defines each birth, not the paper's scalable lifted-Delaunay algorithm. It enumerates every candidate minimizer of that planar convex problem:

- the unconstrained centres of the smallest enclosing disk (a vertex, the midpoint of two, the circumcentre of three);
- on each cell boundary line, the projections of the vertices and the points where two squared distances switch;
- the intersections of two cell boundary lines.

The minimizer is among them, so the smallest feasible value is the birth. Faces come before cofaces, and each emitted value is raised to its faces' largest, so rounding never puts a face after a coface. There is no flag completion and no random perturbation.

Two properties make the complex useful:

- The simplices whose vertices all have colour 0 form the alpha complex of the survivors, with that complex's values up to rounding (closed Voronoi cells). Restricting the alpha complex of the whole cloud to the survivors does not give these values.
- The whole complex has, at every radius, the homotopy type of the union of all the balls, and the inclusion of the colour-0 subcomplex models the inclusion of the survivors' union into it. The compatible nerve and homotopy statements are Lemmas 3.4–3.5 and Theorem 3.8 of [Cultrera di Montesano et al.](/references/#cultrera-di-montesano-et-al) (Chromatic Alpha Complexes).

There is no `coupledAlphaPersistence`: the whole complex has the diagram of the planar alpha complex of all the points, and its use is the inclusion of the survivors' subcomplex, which `persistence` of either complex does not give. The function emits the complex; the maps come from persistence of the two subcomplexes, or from the [commutative-ladder engine](/guides/commutative-ladders/).

## Example

```js
import { load, pointCloud, coupledAlphaComplex, materialize, flatten, persistence } from '@topolab/tda';

await load();

const colors = [0, 0, 0, 0, 1];
const points = pointCloud([[1, 0], [0, 1], [-1, 0], [0, -1], [0, 0]]);
const upper = coupledAlphaComplex(points, { colors, maxSimplexDim: 2 });
const lower = materialize(upper).filter((s) => s.vertices.every((v) => colors[v] === 0));
console.log(upper.filtrations.length, lower.length);  // 25, 14

// Over Z/2 the survivors' H1 is [0.5, 1); the whole complex has no H1.
console.log(Array.from(persistence(flatten(lower, 'squaredRadius')).pairs[1])); // [0.5, 1]
console.log(Array.from(persistence(upper).pairs[1]));  // []
```

The four survivors form a square whose loop is created at squared radius 0.5 and filled at 1; the deleted centre point fills it in the whole complex.

## Both rows of a commutative ladder from one call

Take squared radii `t_1 < … < t_n`. A simplex enters the upper row at the first column `c` with value `≤ t_c`, and the lower row at the same column if all its vertices have colour 0 (never otherwise). The rows then nest and every square commutes, which is the input `decomposeCL4` and `intervalApproximation` take:

```js
import { load as loadTda, pointCloud, coupledAlphaComplex } from '@topolab/tda';
import { load, decomposeCL4 } from '@topolab/tda/ladder';

await loadTda();
await load();

const colors = [0, 0, 0, 0, 1];
const points = pointCloud([[1, 0], [0, 1], [-1, 0], [0, -1], [0, 0]]);
const upper = coupledAlphaComplex(points, { colors, maxSimplexDim: 2 });

const columns = [0.25, 0.5, 0.75, 1]; // t_1 < … < t_4, squared radii
const n = upper.filtrations.length;
const up = new Uint32Array(n), low = new Uint32Array(n);
for (let i = 0; i < n; i++) {
  up[i] = columns.findIndex((t) => upper.filtrations[i] <= t) + 1; // 0 = never
  let survivors = true;
  for (let j = upper.offsets[i]; j < upper.offsets[i + 1]; j++) survivors &&= colors[upper.vertices[j]] === 0;
  low[i] = survivors ? up[i] : 0;
}
const d = decomposeCL4({ n: 4, offsets: upper.offsets, vertices: upper.vertices, lower: low, upper: up }, { dim: 1 });
console.log(d.summands.map((s) => `${s.name} × ${s.multiplicity}`)); // ['[2,3]_1 × 1']
```

One summand, `[2,3]_1`: a loop of the survivors (the lower row) that the deleted point fills in the upper row.

## Options

| Option | Type | Default | Meaning |
|---|---|---|---|
| `colors` | `ArrayLike<number>` | required | One colour per point: 0 for a survivor, 1 for a deleted point. |
| `maxSquaredRadius` | `number` | `Infinity` | Inclusive cutoff on the squared radius, non-negative (0 keeps the vertices and the simplices of coincident points). |
| `maxSimplexDim` | `number` | 3 | Largest simplex dimension, an integer from 0 to 3. |

The result is a complex `{ vertices, offsets, filtrations, scale: 'squaredRadius' }` in the documented order (value, dimension, then lexicographic on the increasing vertex lists). Vertex ids are input indices, coincident points included.

## Conventions and limits

- **Squared radii.** The cutoff and every value are squared radii, as in [`alphaComplex`](/guides/alpha-complex/). The Čech builders report radii (scale `'radius'`): square them before comparing. See [Filtrations and scales](/concepts/filtrations-and-scales/).
- **The cutoff is inclusive.** Zero is a real cutoff (the vertices, and the simplices of coincident points); omission or `Infinity` means no bound, and a negative or NaN cutoff is a `RangeError`. (`alphaComplex` and `kFoldCoverComplex` take only a positive cutoff.)
- **Bounded by design.** Points are planar (`d = 2`), at most 24 of them (more is a `RangeError`), and `maxSimplexDim` is 0 to 3, so there are at most 12,950 candidate subsets. `colors` must hold one 0 or 1 per point: an entry that is not a number (or `colors` that is not an array) is a `TypeError` naming it, and a wrong length or a number other than 0 or 1 a `RangeError`.
- **Which dimension to ask for.** Dimension 3 holds the whole nerve for generic planar input. Exact duplicates or cocircular closed-cell ties can create higher-dimensional faces, and those are not emitted. Dimension 2 preserves H0 and H1 of the whole nerve, and their inclusion maps, because their chain groups and boundaries use only vertices, edges and triangles. H2 of the dimension-2 skeleton is not H2 of the nerve.
- **Precision.** The input is translated and scaled to unit size first, and cell membership uses a relative residual tolerance of `1e-12`; decisions closer than that to a tie are not certified exact. Each birth is computed in IEEE binary128 (quadruple precision, in software). Non-finite input and arithmetic overflow are refused with a message. Near-degenerate input can produce very large births; a finite cutoff bounds them.

## Checks

The Rust tests check all 131 subsets of dimension at most 3 in four small clouds against a separate disk/halfspace arrangement feasibility oracle, compare 180 homology image ranks against the Čech builder (vertical survivor maps, horizontal maps and their diagonal composites), and compare a generic one-colour cloud with the weighted alpha builder. On six random clouds of 10 to 24 points the builder was checked against an independent oracle: every subset of size at most 3 (6,001) against a linear-programming feasibility test and an SLSQP minimization (SciPy), largest relative difference 6e-14; the survivor subcomplexes equal Python GUDHI 3.12's alpha complexes of the survivors, and the H0/H1 diagrams of the whole complexes equal GUDHI's alpha diagrams of the whole clouds. These finite corpora are evidence, not a proof. See [Numerical contracts](/concepts/numerical-contracts/).

API: [`coupledAlphaComplex`](/api/js/).
