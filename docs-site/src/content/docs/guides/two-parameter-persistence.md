---
title: Two-parameter persistence
description: Minimal presentations, bigraded Betti numbers, the Hilbert function, the barcode along a line (the fibered barcode), RIVET's augmented arrangement and coarsening of a two-parameter persistence module over Z/2, for function-Rips and degree-Rips bifiltrations and for any bifiltered complex.
---

## What is computed

A bifiltration is a complex whose cells each carry a grade `(x, y)`; the cells of grade at most `(a, r)` in both coordinates form a complex `K(a, r)`. The homology `H_k(K(a, r))` with the maps of the inclusions is a module over the plane, and it has no barcode: what is read off it instead is what RIVET reads off it [@lesnick-and-wright-2015].

| Object | Function | Meaning |
|---|---|---|
| Minimal presentation | `functionRipsPresentation`, `degreeRipsPresentation`, `bifiltrationPresentation`, `firepPresentation` | Generators and relations with their grades, and each relation as a sum of generators; the smallest such description of the module. From a function-Rips or degree-Rips bifiltration, any bifiltered complex, or a FIRep (a chain complex of free bigraded modules). |
| Bigraded Betti numbers | `bigradedBetti` | The grades of the generators (ξ₀), of the relations (ξ₁) and of the relations among relations (ξ₂), with multiplicity. |
| Hilbert function | `bigradedBetti` | The dimension of the module at every point of the plane. |
| Fibered barcode | `fiberedBarcode` | For a line of non-negative slope, the barcode of the module restricted to the line. |
| Augmented arrangement | `augmentedArrangement` (`@topolab/tda/experimental`) | The lines cut into cells, each with a barcode template: the barcode along any line, read off its cell. |
| Coarsened module | `coarsenPresentation` | The module on RIVET's grid of bins (`--xbins`, `--ybins`): every grade rounded up to the grid. |
| RIVET input files | `parseRivetInput`, `rivetPresentation` | The data of a RIVET input file, and the module it describes, built as RIVET builds it. |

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
console.log(Array.from(b.b0));       // [0, 1]: the square, created at value 0 and distance 1
console.log(Array.from(b.b1));       // [1, 1, 0, 1.414…]: it is destroyed at (1, 1) and at (0, √2)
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

With `gradeOffsets` the complex is multicritical: cell `k` has the grades number `gradeOffsets[k]` to `gradeOffsets[k + 1]` of `grades` and is present from each of them on, and a facet must be present wherever its cell is. The module is computed from a chain complex of free modules with the same homology (the free implicit representation [@lesnick-and-wright-2015, section 5.2]): one generator per cell and grade, and one relation per pair of consecutive grades of a cell.

## The presentation

Both functions return `{ xs, ys, generators, relations, offsets, rows, degree }`, a plain object of typed arrays:

- `xs` and `ys`: the distinct coordinates of the grades, increasing;
- `generators` and `relations`: one `[x index, y index]` pair per generator and per relation, into `xs` and `ys`;
- relation `j` is the sum of the generators `rows[offsets[j] .. offsets[j + 1]]`.

Relations are ordered by `y`, then `x`. The presentation is minimal: no relation involves a generator of its own grade. `bigradedBetti` and `fiberedBarcode` take this object back, so nothing stays in the module between calls and a presentation can be stored or sent to a worker.

## Barcodes along lines

A line of non-negative slope is totally ordered, so the module restricted to it is a one-parameter module with a barcode. `fiberedBarcode(presentation, line)` takes `{ point, direction }` (both coordinates of the direction non-negative, not both zero) or `{ point, angle }` (degrees from the first axis, 0 to 90), and returns `{ pairs, point, direction }`: `pairs` is `[birth, death, …]` in the line's parameter `t`, the point of the line at `t` being `point + t · direction` with `direction` of unit length; `death` is `Infinity` for a class that persists along the rest of the line. An array of lines returns an array of barcodes from one call.

The line is built once, by the Rust core (`Line::new` and `Line::from_angle` of the crate `topolab-tda`): a direction is normalised there, and an angle becomes a direction there, 0, 45 and 90 degrees exactly and other angles from the cosine and sine of the `libm` crate (a port of musl's). The barcode's `point` and `direction` are that line. A barcode is therefore the same bits in every JavaScript engine, in the Python package and from the crate.

A grade enters the line at its push: the first point of the line that is at least the grade in both coordinates. Pushes are computed in double precision, so when a line passes exactly through a point `(x of one grade, y of another)`, two pushes that are equal on paper can differ by a rounding error, which shows as a bar of that length.

The barcode of one line costs a reduction of the presentation, which is small: microseconds to a fraction of a millisecond for the examples on this page.

## Many lines: the augmented arrangement

`augmentedArrangement(presentation)`, from `@topolab/tda/experimental`, computes RIVET's augmented arrangement [@lesnick-and-wright-2015] once, and its `fiberedBarcode(line or lines)` then answers with the same arrays as `fiberedBarcode(presentation, lines)`, read off a stored template instead of a reduction:

```js
import { load, pointCloud, functionRipsPresentation, fiberedBarcode } from '@topolab/tda';
import { augmentedArrangement } from '@topolab/tda/experimental';

await load();

// Twelve points on a ring, with function values 0, 1, 2 in turn.
const points = pointCloud([[0, 2], [1, 1.7], [1.7, 1], [2, 0], [1.7, -1], [1, -1.7],
  [0, -2], [-1, -1.7], [-1.7, -1], [-2, 0], [-1.7, 1], [-1, 1.7]]);
const p = functionRipsPresentation(points, Array.from({ length: 12 }, (_, i) => i % 3), { degree: 1 });

const arrangement = augmentedArrangement(p);
const lines = [{ point: [0, 0], angle: 30 }, { point: [1, 0], angle: 90 }, { point: [0, 2], angle: 0 }];
const fromCells = arrangement.fiberedBarcode(lines).map((b) => Array.from(b.pairs));
const reduced = fiberedBarcode(p, lines).map((b) => Array.from(b.pairs));
console.log(JSON.stringify(fromCells) === JSON.stringify(reduced)); // true
console.log(arrangement.cells, arrangement.templates);
arrangement.dispose(); // or unload()
```

Along a line, the barcode depends only on the order of the pushes of the grades. Two incomparable grades `a` and `b` are pushed together exactly when the line passes through their least upper bound, an *anchor*, and in one order or the other as it passes above or below it. The lines through an anchor form a segment in the space of lines; these segments cut it into cells, and every line inside a cell orders the generators one way and the relations one way. Each cell keeps the pairing of that reduction as pairs of grades, its *barcode template*: the barcode along a line of the cell is `[push(a), push(b))` for each pair, empty intervals left out, and `[push(a), ∞)` for an unpaired generator. A line through anchors takes the template of a cell next to it. Anchors that only reorder a generator against a relation change no template and are left out.

The cells come from a sweep over the segments with exact signs, and the templates from vineyard updates of the reduction [@cohen-steiner-edelsbrunner-and-morozov-2006]: crossing a segment exchanges two blocks of generators and two blocks of relations, one adjacent transposition at a time, along a minimum spanning tree of the cells weighted by the number of transpositions. Cells with the same pairing share one stored template. A query finds the line's cell among the anchors (linear in their number) and pushes the template's grades.

The handle reports `anchors` (their grades, `[x, y, …]`), `cells` and `templates`. On 2026-11-28 its barcodes agreed with those of RIVET 1.1.0's own augmented arrangement on all 29,600 lines of the comparison in the repository's `benchmarks/two_parameter` (function-Rips modules of integer metric spaces, uncoarsened and coarsened to 5, 12 and 30 bins, horizontal and vertical lines through grades included), and they agree with `fiberedBarcode` on random and degenerate lines in the Rust tests.

The number of cells grows with the square of the number of anchors, and the work with the cells times the transpositions between them. On one Apple M2 Ultra (the Rust core natively, release build, 2026-11-28, with other work running: load average about 20), degree-1 function-Rips modules of random points in the unit square with integer function values gave:

| Points, function values | Generators, relations | Anchors | Cells | Templates | Build | Peak memory | One barcode: arrangement, reduction |
|---|---|---|---|---|---|---|---|
| 300, 16 | 177, 282 | 2,094 | 728,949 | 4,769 | 0.51 s | 90 MB | 7.7 µs, 18 µs |
| 600, 20 | 394, 611 | 5,887 | 5,929,197 | 21,445 | 6.4 s | 708 MB | 22 µs, 48 µs |

A built arrangement keeps about 48 bytes a cell (two edges of 12 bytes, a vertex with its anchors, a template id); the peak while building is about 120. Locating one line scans the anchors, with exact signs only where a double-precision estimate is too close to call. An array of lines is located by one sweep through the arrangement instead (the lines sorted by slope, each found by a binary search among the segments at its slope) when that is cheaper: 2,000 lines took 5.2 ms that way against 14 ms one by one on the first module above. Coarsen large modules first.

## Coarsening

`coarsenPresentation(presentation, { xbins, ybins, xRange, yRange })` is RIVET's coarsening (`--xbins`, `--ybins`): `xbins` grid values evenly spaced over `xRange` (default: the range of the grades' first coordinates), the last at its end, the same for `y`, and every grade rounded up to the grid. The coarsened module at a point is the module at the largest grid point below it; on a bifiltration this is rounding every cell's grade up. An axis with `xbins` 0 (the default), or with at most `xbins` distinct grades, is left as it is. The result is a minimal presentation again, and every interval's ends move up to the grid:

```js
import { load, pointCloud, functionRipsPresentation, coarsenPresentation, fiberedBarcode } from '@topolab/tda';

await load();

// Three points on a line at 0, 1 and 3.5: H0 has three classes, two destroyed at distances 1 and 2.5.
const p = functionRipsPresentation(pointCloud([[0, 0], [1, 0], [3.5, 0]]), [0, 0, 0], { degree: 0 });
console.log(Array.from(p.ys)); // [0, 1, 2.5]

// Two bins on the distance axis: the grid 1.25, 2.5; the classes are created at 1.25, and one is destroyed there.
const coarse = coarsenPresentation(p, { ybins: 2 });
console.log(Array.from(coarse.ys)); // [1.25, 2.5]
// Along the vertical line at x = 1, past every function value:
console.log(Array.from(fiberedBarcode(coarse, { point: [1, 0], angle: 90 }).pairs)); // [1.25, 2.5, 1.25, Infinity]
```

To coarsen as RIVET does on a function-Rips bifiltration, give the ranges RIVET takes: the function values' `[min, max]` and `[0, largest distance]`.

## RIVET's input files

`parseRivetInput(text)` reads a RIVET input data file (the six kinds of RIVET 1.1's documentation: `points`, `points_fn`, `metric`, `metric_fn`, `bifiltration`, multicritical included, and `firep`) into plain data: `{ datatype, flags, points, distances, values, maxDistance, bifiltration, firep }`, the fields its kind has, in this package's types. A distance matrix is read in either documented form, a bifiltration's simplices become cells with their facets, and `--xreverse` or `--yreverse` on a bifiltration negates that coordinate of every grade so that it increases. A malformed file is refused with a `TypeError` (a value of the wrong kind, such as a token that is not a number) or a `RangeError` (a wrong count, an index out of range, an unknown `--datatype`), and the message names the line.

`rivetPresentation(text, { degree })` takes the text of a file and computes its module as RIVET builds it: function-Rips for a cloud or metric space with function values, degree-Rips without them or with `--bifil degree` (its first coordinate is minus the degree, as RIVET prints it), both up to `--maxdist`; the bifiltration; or the homology of the FIRep (also `firepPresentation(firep)`). `--xreverse` on function values filters by decreasing value. `degree` defaults to 0, as RIVET's `--homology` does (the other presentation functions default to 1). The Rust core reads the file for both functions (`parse_rivet_input` and `rivet_presentation` of the crate `topolab-tda`, which the Python package calls too), so both need the module; `parseRivetInput` is there to read a file's data, and `rivetPresentation` does not take its result.

RIVET's built-in functions are computed as RIVET computes them, from the points or the metric space, and give the function-Rips bifiltration by decreasing value: `--function balldensity[r]` is the number of points within `r` of a point (itself included), `gaussian[σ]` the sum of `exp(−d²/(2σ²))` over the points, both scaled to sum to 1, and `eccentricity[p]` the `p`-mean of a point's distances, `(Σ d^p / n)^(1/p)`. Empty brackets take RIVET's defaults: `r` and `σ` are entry `⌊M/5⌋ − 1` of the distances of all `M` pairs in increasing order (RIVET's 20th percentile), `p` is 1. On a `points` or `metric` file `--bifil function` alone means `balldensity[]`, as in RIVET. `--function user` on a file without values is refused.

```js
import { load, parseRivetInput, rivetPresentation, bigradedBetti } from '@topolab/tda';

await load();

// RIVET's own FIRep example: a triangle's boundary present from (0, 0), filled in at (1, 0) and at (0, 1).
const text = `--datatype firep
2 3 3
1 0 ; 0 1 2
0 1 ; 0 1 2
0 0 ; 1 2
0 0 ; 0 2
0 0 ; 0 1`;
console.log(parseRivetInput(text).firep.lowRank); // 3
const b = bigradedBetti(rivetPresentation(text, { degree: 1 }));
console.log(Array.from(b.b0), Array.from(b.b1), Array.from(b.b2)); // [0, 0], [1, 0, 0, 1], [1, 1]
```

On 2026-11-30 the Betti numbers of `rivetPresentation` equalled those RIVET 1.1.0 prints (`--betti`) on 1,199 of 1,199 random files of the kinds `metric_fn`, `metric`, `bifiltration` (one grade or several a simplex), `firep`, and point clouds and metric spaces with each built-in function, in degrees 0 and 1 (`benchmarks/two_parameter/rivet_inputs.mjs` in the repository); RIVET stopped with an error on one more, a `gaussian[]` whose default deviation is 0.

Where RIVET 1.1.0 departs from its documentation, this package follows the documentation: RIVET ignores `--function` written inside a `points` or `metric` file (it honours it on the command line), filters `gaussian` by increasing value on a file with values unless `--xreverse` is given, and truncates the eccentricity exponent to an integer.

## How it is computed

The input is a chain complex of free bigraded modules `C_{k+1} → C_k → C_{k−1}`. First the local pairs [@fugacci-and-kerber-2019] are cancelled: a generator of `C_{k+1}` whose boundary, after the generators of its grade before it are subtracted, has a term of its own grade cancels against that term, and both leave the complex. Then a basis of the kernel of the second map and a minimal set of generators of the image of the first are found by the bigraded matrix reduction [@lesnick-and-wright-2022], with the column queue of Kerber and Rolle [@kerber-and-rolle-2021]: columns are reduced again only when another column takes their pivot. When few generators of `C_k` are left, the columns are bit vectors. The generators of the image written in the basis of the kernel are a presentation, which is made minimal by cancelling every relation against a generator of its own grade. ξ₂ is a basis of the kernel of the presentation matrix, and the Hilbert function is the sum of ξ₀ − ξ₁ + ξ₂ over the grades below each point.

For the function-Rips bifiltration in degrees 0 and 1 most of the complex is cancelled before any matrix exists, by two cases of the local pairs that can be read off the distances:

- Fix an edge `e` and call its lens the points nearer to both of its ends than `e` is long. Two triangles on `e` whose apexes are adjacent in the lens differ by triangles with a shorter longest edge, so one triangle is kept for each group of apexes that cannot be joined this way (found by a bounded search; a triangle the search cannot decide is kept).
- An edge whose first triangle has the edge's own grade cancels against it, and is replaced by the two other edges of that triangle wherever it occurs.

Degree 2 is the same one dimension up: a triangle on `e` whose apex has an earlier neighbour in the lens cancels against the tetrahedron on `e` with those two apexes, and a tetrahedron is kept only when no earlier neighbour of its later apex is adjacent to its earlier one.

What is left is reduced as above. For one cloud of 1,000 points (a noisy circle with outliers, the function the distance to the 5th nearest neighbour) in degree 1, the complex has 166,667,500 simplices, and 1,845 edges and 1,064 triangles reach the matrix reduction.

## Limits

- Z/2 coefficients only (as in RIVET).
- The augmented arrangement's cells grow with the square of the number of anchors (memory above); a single query is linear in the number of anchors.
- The degree-Rips bifiltration and other multicritical input go through the general reduction, with no cancellation beforehand.
- Function-Rips input in degrees 0, 1 and 2 keeps every pair of points within `maxEdgeLength` in memory, about 40 bytes a pair (2 GB for 10,000 points with no `maxEdgeLength`), and is refused above 46,000 points.
- Grades must be finite.
- RIVET's module invariants files (`.rivet`, the input of its viewer) are not read or written.
