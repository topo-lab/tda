---
title: Two-parameter persistence
description: Minimal presentations, bigraded Betti numbers, the Hilbert function and the barcode along a line (the fibered barcode) of a two-parameter persistence module over Z/2, for function-Rips and degree-Rips bifiltrations and for any bifiltered complex.
---

## What is computed

A bifiltration is a complex whose cells each carry a grade `(x, y)`; the cells of grade at most `(a, r)` in both coordinates form a complex `K(a, r)`. The homology `H_k(K(a, r))` with the maps of the inclusions is a module over the plane, and it has no barcode: what is read off it instead is what RIVET reads off it ([Lesnick and Wright 2015](/references/#lesnick-and-wright-2015)).

| Object | Function | Meaning |
|---|---|---|
| Minimal presentation | `functionRipsPresentation`, `degreeRipsPresentation`, `bifiltrationPresentation` | Generators and relations with their grades, and each relation as a sum of generators; the smallest such description of the module. |
| Bigraded Betti numbers | `bigradedBetti` | The grades of the generators (ξ₀), of the relations (ξ₁) and of the relations among relations (ξ₂), with multiplicity. |
| Hilbert function | `bigradedBetti` | The dimension of the module at every point of the plane. |
| Fibered barcode | `fiberedBarcode` | For a line of non-negative slope, the barcode of the module restricted to the line. |

Coefficients are Z/2.

## The function-Rips bifiltration

`functionRipsPresentation(points, values, { degree, maxEdgeLength })` takes a point cloud or a distance matrix and one function value per point. The simplex on a set of points is present at `(a, r)` when every point has value at most `a` and every pair is at distance at most `r`: its grade is (largest value, longest edge). With a codensity as the function (for instance the distance to the k-th nearest neighbour), a small `a` keeps the dense part of the cloud, which is what makes the result stable to outliers where the Rips barcode is not.

```js
import { load, pointCloud, functionRipsPresentation, bigradedBetti, fiberedBarcode } from '@topolab/tda';

await load();

// Four corners of a unit square, and its centre with a larger value.
const points = pointCloud([[0, 0], [1, 0], [1, 1], [0, 1], [0.5, 0.5]]);
const values = [0, 0, 0, 0, 1];

const p = functionRipsPresentation(points, values, { degree: 1 });
const b = bigradedBetti(p);
console.log(Array.from(b.b0));       // [0, 1]: the square, born at value 0 and distance 1
console.log(Array.from(b.b1));       // [1, 1, 0, 1.414…]: it dies at (1, 1) and at (0, √2)
console.log(Array.from(b.hilbert));  // [1, 0, 0, 0] on the grid xs = [0, 1], ys = [1, 1.414…]

// The barcode up the line a = 0: the Rips barcode of the four corners.
const bar = fiberedBarcode(p, { point: [0, 0], angle: 90 });
console.log(Array.from(bar.pairs));  // [1, 1.414…]
```

Degrees 0, 1 and 2 are computed from the distances without building the complex (see [How it is computed](#how-it-is-computed)): degrees 0 and 1 take thousands of points, degree 2 hundreds. Higher degrees build the complex up to dimension `degree + 1`.

## The degree-Rips bifiltration

`degreeRipsPresentation(points, { degree, maxEdgeLength })` needs no function: at `(−k, r)` it is the Rips complex at scale `r` on the points with at least `k` other points within `r` (Blumberg and Lesnick, "Stability of 2-parameter persistent homology"; the default bifiltration of a point cloud in RIVET). The first coordinate is minus the degree, so that the complex grows along both axes: `(0, r)` is the Rips complex, and moving left keeps the points in denser regions.

A simplex here has several minimal grades (one per degree its points reach), so the bifiltration is multicritical, and the cost grows with the number of simplices times the number of points. There is no fast path for it yet: about 60 points in degree 1 take a second, 100 points over ten.

## Any bifiltered complex

`bifiltrationPresentation({ dims, grades, offsets, facets }, { degree })` takes cells in any order: `dims[k]` the dimension of cell `k`, `(grades[2k], grades[2k + 1])` its grade, and `facets[offsets[k] .. offsets[k + 1]]` the indices of its facets (none for a vertex). Every facet must have a grade at most its cell's in both coordinates; anything else is refused with a `RangeError` naming the cell.

With `gradeOffsets` the complex is multicritical: cell `k` has the grades number `gradeOffsets[k]` to `gradeOffsets[k + 1]` of `grades` and is present from each of them on, and a facet must be present wherever its cell is. The module is computed from a chain complex of free modules with the same homology (the free implicit representation of [Lesnick and Wright 2015](/references/#lesnick-and-wright-2015), section 5.2): one generator per cell and grade, and one relation per pair of consecutive grades of a cell.

## The presentation

Both functions return `{ xs, ys, generators, relations, offsets, rows, degree }`, a plain object of typed arrays:

- `xs` and `ys`: the distinct coordinates of the grades, increasing;
- `generators` and `relations`: one `[x index, y index]` pair per generator and per relation, into `xs` and `ys`;
- relation `j` is the sum of the generators `rows[offsets[j] .. offsets[j + 1]]`.

Relations are ordered by `y`, then `x`. The presentation is minimal: no relation involves a generator of its own grade. `bigradedBetti` and `fiberedBarcode` take this object back, so nothing stays in the module between calls and a presentation can be stored or sent to a worker.

## Barcodes along lines

A line of non-negative slope is totally ordered, so the module restricted to it is a one-parameter module with a barcode. `fiberedBarcode(presentation, line)` takes `{ point, direction }` (both coordinates of the direction non-negative, not both zero) or `{ point, angle }` (degrees from the first axis, 0 to 90), and returns `{ pairs, point, direction }`: `pairs` is `[birth, death, …]` in the line's parameter `t`, the point of the line at `t` being `point + t · direction` with `direction` of unit length; `death` is `Infinity` for a class that never dies. An array of lines returns an array of barcodes from one call.

A grade enters the line at its push: the first point of the line that is at least the grade in both coordinates. Pushes are computed in double precision, so when a line passes exactly through a point `(x of one grade, y of another)`, two pushes that are equal on paper can differ by a rounding error, which shows as a bar of that length. The angles 0, 45 and 90 are exact.

The barcode of one line costs a reduction of the presentation, which is small: microseconds to a fraction of a millisecond for the examples on this page. The augmented arrangement of RIVET, which answers a query in time logarithmic in its size after a precomputation, is not implemented.

## How it is computed

The input is a chain complex of free bigraded modules `C_{k+1} → C_k → C_{k−1}`. First the local pairs of [Fugacci and Kerber 2019](/references/#fugacci-and-kerber-2019) are cancelled: a generator of `C_{k+1}` whose boundary, after the generators of its grade before it are subtracted, has a term of its own grade cancels against that term, and both leave the complex. Then a basis of the kernel of the second map and a minimal set of generators of the image of the first are found by the bigraded matrix reduction of [Lesnick and Wright 2022](/references/#lesnick-and-wright-2022), with the column queue of [Kerber and Rolle 2021](/references/#kerber-and-rolle-2021): columns are reduced again only when another column takes their pivot. When few generators of `C_k` are left, the columns are bit vectors. The generators of the image written in the basis of the kernel are a presentation, which is made minimal by cancelling every relation against a generator of its own grade. ξ₂ is a basis of the kernel of the presentation matrix, and the Hilbert function is the sum of ξ₀ − ξ₁ + ξ₂ over the grades below each point.

For the function-Rips bifiltration in degrees 0 and 1 most of the complex is cancelled before any matrix exists, by two cases of the local pairs that can be read off the distances:

- Fix an edge `e` and call its lens the points nearer to both of its ends than `e` is long. Two triangles on `e` whose apexes are adjacent in the lens differ by triangles with a shorter longest edge, so one triangle is kept for each group of apexes that cannot be joined this way (found by a bounded search; a triangle the search cannot decide is kept).
- An edge whose first triangle has the edge's own grade cancels against it, and is replaced by the two other edges of that triangle wherever it occurs.

Degree 2 is the same one dimension up: a triangle on `e` whose apex has an earlier neighbour in the lens cancels against the tetrahedron on `e` with those two apexes, and a tetrahedron is kept only when no earlier neighbour of its later apex is adjacent to its earlier one.

What is left is reduced as above. For one cloud of 1,000 points (a noisy circle with outliers, the function the distance to the 5th nearest neighbour) in degree 1, the complex has 166,667,500 simplices, and 1,845 edges and 1,064 triangles reach the matrix reduction.

## Limits

- Z/2 coefficients only.
- The degree-Rips bifiltration and other multicritical input go through the general reduction, with no cancellation beforehand.
- Function-Rips input in degrees 0, 1 and 2 keeps every pair of points within `maxEdgeLength` in memory, about 40 bytes a pair (2 GB for 10,000 points with no `maxEdgeLength`), and is refused above 46,000 points.
- Grades must be finite.
