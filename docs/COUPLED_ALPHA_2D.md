# Planar coupled alpha complex

`coupledAlphaComplex(points, { colors, maxSquaredRadius, maxSimplexDim = 3 })`
builds the coupled alpha complex of a planar two-colour point cloud, following [Reani–Bobrowski, Definition 3.1 and §4.2,
Eq. (7)](https://arxiv.org/abs/2105.08113). It is this repository's own
bounded solver of the convex problem that defines each birth, not the
paper's scalable lifted-Delaunay algorithm. No implementation of the paper
was installed, run or read (see [REFERENCES.md](REFERENCES.md)).

```js
import * as tda from '@topolab/tda-wasm';

await tda.load();
const colors = [0, 0, 0, 0, 1];
const points = tda.pointCloud([[1, 0], [0, 1], [-1, 0], [0, -1], [0, 0]]);
const upper = tda.coupledAlphaComplex(points, { colors, maxSimplexDim: 2 });
const lower = tda.materialize(upper).filter((s) => s.vertices.every((v) => colors[v] === 0));
// Over F2, the survivors' H1 is [0.5, 1); the whole complex has no H1.
```

## What it computes

Points are an unweighted planar point cloud `{ coords, d: 2 }` (`coords` a
`Float64Array` `[x0, y0, x1, y1, ...]`; `pointCloud(rows)` converts nested
arrays). `colors` holds one 0 or 1 per point: colour 0 marks the survivors and
colour 1 the deleted points. Vertex ids are input indices, coincident points
included. The result is a complex `{ vertices, offsets, filtrations, scale:
'squaredRadius' }` in the documented order (value, dimension, then
lexicographic on the increasing vertex lists; `Complex` in `src/types.ts`).

At radius `r`, point `p` stands for the convex set
`B(p, r) ∩ Vor(p, points of p's colour)`. A simplex is born at the minimum,
over the common part of its vertices' own-colour Voronoi cells, of the
largest squared distance to its vertices. The solver
(`rust/tda-core/src/coupled_alpha`) enumerates every candidate minimizer of
that planar convex problem:

- the unconstrained centres of the smallest enclosing disk (a vertex, the
  midpoint of two, the circumcentre of three);
- on each cell boundary line, the projections of the vertices and the points
  where two squared distances switch;
- the intersections of two cell boundary lines.

The minimizer is among them, so the smallest feasible value is the birth.
Faces come before cofaces, and each emitted value is raised to its faces'
largest, so rounding never puts a face after a coface. There is no flag
completion and no random perturbation.

The colour-0 sub-complex has the values of the ordinary alpha complex of the
survivor cloud (closed Voronoi cells), up to rounding. Restricting the alpha
complex of the whole cloud to the survivors does not give these values. The
whole complex has, at every radius, the homotopy type of the union of all
the balls, and the inclusion of the colour-0 sub-complex models the
inclusion of the survivors' union into it. See
[Chromatic Alpha Complexes, Lemmas 3.4–3.5 and Theorem 3.8](https://arxiv.org/abs/2212.03128)
for the compatible nerve and homotopy statements. The function emits the
complex; it does not compute the maps itself. Those come from persistence
of the two sub-complexes, or from the commutative-ladder engine below.

## Use with `@topolab/tda-wasm/ladder`

One call gives both rows of a commutative ladder. Take squared radii
`t_1 < … < t_n`. A simplex enters the upper row at the first column `c`
with value `≤ t_c`, and the lower row at the same column if all its
vertices have colour 0 (never otherwise). The rows then nest and every
square commutes, which is the input `decomposeCL4` and
`intervalApproximation` take ([LADDER.md](LADDER.md)):

```js
import { load, decomposeCL4 } from '@topolab/tda-wasm/ladder';

await load();
const columns = [0.25, 0.5, 0.75, 1];   // t_1 < … < t_4, squared radii
const n = upper.filtrations.length;
const up = new Uint32Array(n), low = new Uint32Array(n);
for (let i = 0; i < n; i++) {
  up[i] = columns.findIndex((t) => upper.filtrations[i] <= t) + 1;  // 0 = never
  let survivors = true;
  for (let j = upper.offsets[i]; j < upper.offsets[i + 1]; j++) survivors &&= colors[upper.vertices[j]] === 0;
  low[i] = survivors ? up[i] : 0;
}
decomposeCL4({ n: 4, offsets: upper.offsets, vertices: upper.vertices, lower: low, upper: up }, { dim: 1 });
// one summand, [2,3]_1: a loop of the survivors that the deleted point fills
```

## Conventions and limits

The cutoff `maxSquaredRadius` and every value are **squared radii** (scale
`'squaredRadius'`), as in `alphaComplex`. The Čech builders report radii
(scale `'radius'`): square them before comparing. The cutoff is inclusive.
Zero is a real cutoff (the vertices, and the simplices of coincident
points); omission or `Infinity` means no bound, and a negative or NaN cutoff
is a `RangeError`. `alphaComplex` and `kFoldCoverComplex` take only a
positive cutoff.

At most 24 points (more is a `RangeError`), and a `maxSimplexDim` of 0 to 3, so there are at
most 12,950 candidate subsets. Dimension 3 holds the whole nerve for generic
planar input. Exact duplicates or cocircular closed-cell ties can create
higher-dimensional faces, and those are not emitted. Dimension 2 preserves
H0 and H1 of the whole nerve, and their inclusion maps, because their chain
groups and boundaries use only vertices, edges and triangles. H2 of the
dimension-2 skeleton is not H2 of the nerve.

Geometry is floating point. The input is translated and scaled to unit size
first, and cell membership uses a relative residual tolerance of `1e-12`.
Decisions closer than that to a tie are not certified exact. Arithmetic is
in `long double`: 64-bit on Apple arm64, 80-bit on x86-64 Linux and
binary128 (in software) in WebAssembly, so the native tests and the module
can differ in the last bits. The tests compare with tolerances, not bit for
bit. Non-finite input and arithmetic overflow are refused with a message.
Near degenerate input can produce huge births; a finite cutoff bounds them.

Cost, measured on 2026-10-10 (Apple M2 Ultra, Node 24.4, release build,
median of 5): one call at the 24-point cap with dimension 3 takes 360 ms
for a random two-colour cloud and 515 ms for a one-colour cloud in the
module, and under 10 ms in a native `-O2` build of the header.

## Tests

`rust/tda-core/tests/coupled_alpha_properties.rs` (7 tests, ported on
2026-10-16 from the C++ `archive/cpp:test/native/test_coupled_alpha.cpp`, which is on the branch
`archive/cpp` with the rest of the C++) checks all 131 subsets of dimension at most 3 in four small clouds against a separate
disk/halfspace arrangement feasibility oracle. It checks 180 two-degree
comparisons of homology image ranks against the Čech backend (the minimum
enclosing ball values): vertical survivor maps, horizontal maps and their
diagonal composites. It compares a generic one-colour cloud with the
weighted alpha builder (the C++ test compared the C++ builders; the port
compares the Rust ones, which fixtures recorded from the C++ pin bit for
bit: `rust/tda-core/tests/coupled_alpha.rs`), and tests analytic non-flag and loop-filling
witnesses, closed ties, duplicates, rigid motions, labels, cutoffs and caps.

`test/coupled_alpha.test.mjs` runs the built module. It checks analytic
values, F2 persistence of both rows, the survivor sub-complex against the
weighted alpha builder, typed-array input, the input checks, recovery after
a C++ error, and the CL(4) decomposition of the two-row ladder.

Before the port to the typed-array API, the builder was also checked out of
tree against an independent oracle on six random clouds of 10 to 24 points
(2026-10-10). Every subset of size at most 3 (6,001) was checked against a
linear-programming feasibility test and an SLSQP minimization (SciPy), with
largest relative difference 6e-14. The survivor sub-complexes equal Python
GUDHI 3.12's alpha complexes of the survivors, and the H0/H1 diagrams of the
whole complexes equal GUDHI's alpha diagrams of the whole clouds. The ported
build gives the same simplices and value bits on those clouds. These
finite corpora are evidence, not a proof.
