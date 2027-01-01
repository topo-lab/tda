# Numerical contracts and reference checks

These contracts describe the current source and built package. Passing a finite
corpus establishes agreement on those cases; it does not establish correctness
for every input. Experimental status remains attached to the named APIs.

## Platforms the contracts were tested on

Every statement below that two runs give the same bits (Node and browsers, the
module and a recorded oracle, the module in a Linux container) was checked on
**one physical machine, an Apple M2 Ultra (macOS, arm64)**, and on what runs on
it:

- Node 22 and 24;
- Chrome (Chrome for Testing and installed Chrome), Edge, and Playwright's
  Firefox and WebKit, each loading the module directly and bundled by Vite,
  esbuild and webpack (`npm run test:browser`);
- real Safari on macOS and Safari in the iOS 27.1 **Simulator**
  (`npm run test:browser:apple`);
- a linux/amd64 container, which Docker Desktop runs on this machine through
  Rosetta for Linux (`npm run test:rosetta` runs a probe and the affected
  test files there; the browser pages of `npm run test:browser` were run there
  on 2026-10-17, 18 of 18 agreeing with Node).

**Not tested:** Windows, native Linux x86-64 hardware, Android, and physical
iPhones and iPads. The browser versions are those current on the test machine
in October 2026; the minimum versions in MANUAL.md follow from the WebAssembly
features the module needs and were not tested. GitHub's own CI (Ubuntu 24.04,
x86-64) is configured but switched off at the time of writing, so the same
checks have not run there. A result that matters on another platform should be
checked there with the same commands.

Tolerances in this document are of three kinds, and each is named where it is
given: **relative** (a fraction of the exact or reference value, or of its
ulp), **absolute** (the difference itself, in the units of the values, usually
scaled by the extent of the input), and **bit for bit**.

## Filtration monotonicity

Every builder returns a non-decreasing filtration: no face is valued above a
coface, so `persistence` (which stays strict, and refuses a non-monotone
complex supplied by the caller) accepts every builder's output as built. Where
rounding would put a face above a coface — equal exact values computed from
different point subsets, on input whose ties double precision cannot represent —
the builder raises the coface to its faces' values (a face is never lowered).
A raised value is within a few ulps of the exact smallest-enclosing-ball radius
(at most 7 ulps measured over the symmetric corpus of
`test/monotone_filtration.test.mjs`; only the full Čech builder needs the
raise), and within the Čech family's accuracy contract in
dimension 1 to 4 (section "Čech and Delaunay–Čech filtration values"). A
consumer gets exact values whenever the geometry decides them: a simplex
whose minimal ball is a face's ball takes that face's value bit for bit
(`rust/tda-core/src/geometry/cech.rs`, the value rule; the containment test
that decides it is exact).

## Alpha and k-fold filtration values

Every filtration value of the alpha complex (weighted or not, every
affine rank) and of the order-k mosaic is:

- within 2^-44 relatively (at most 512 ulps) of the exact value the
  definition gives on the builder's simplices: the squared radius of the
  power sphere of the simplex's weighted vertices (`r2 + w0 = N / (4 den)`
  in the closed forms of `rust/tda-core/src/geometry/power_sphere.rs`), or
  the value a coface copies to a facet that is not Gabriel, the minimum over
  cofaces and the monotonicity repair applied to those exact values;
- the nearest double, rounded once, for a subnormal result or an exact zero;
- never NaN.

Alpha checks each squared radius before applying the cutoff. If a nonzero
value rounds to zero or infinity, the call fails with a range error.
This includes negative weighted values. Exact zeros, including cancellation
against a weight, are valid. Coupled alpha applies the same check when it
rounds a birth from binary128. At the limits of the double range, if the
edge midpoint lies in both cells, it rounds the squared half-length once
from the original coordinates. The order-k Delaunay mosaic retains its rounding to
signed zero or infinity outside the double range.

The smallest positive double is 2^-1074. With rounding to nearest, ties to
even, magnitudes up to 2^-1075 round to zero and magnitudes from
2^1024 − 2^970 round to infinity. A square of side 2^-536 has an H₁
interval [2^-1074, 2^-1073). Sides 2^-537 and 2^513 give a range error.

Rescale the coordinates by a power of two, say 2^k. Scale weights and
squared-radius cutoffs by 2^(2k). Apply the exponent directly if the
factor itself would overflow or underflow. The returned squared radii
are in the new units.

Simplices whose points have no common orthogonal sphere (affinely dependent
with inconsistent weights, as three collinear points of weight 0), and
those all of whose cofaces are such simplices, are not in the alpha complex
and are left out (the 2D path's triangulation has them where collinear
points lie on the border of the hull).

How. Each squared radius is computed in double from the closed forms with an
a-priori error bound (the absolute-value programs of [25](https://topolab.ai/tda/docs/references/#higham-2002), Lemma 3.3, plus an absolute term for
underflow); when the bound does not certify 2^-44, in double-double
([27](https://topolab.ai/tda/docs/references/#joldes-muller-and-popescu-2017), unit 2^-100); when that does
not either, in exact integer arithmetic with a correctly rounded quotient
(`rust/tda-core/src/geometry/exact_int.rs`). Every Gabriel test (the sign of
a power distance) is a double filter with a proved bound, decided exactly
when the filter cannot. Tiers 1 and 2 return a value only in [2^-1021,
2^1023), where the relative bound implies that the exact value is in the
normal range; the exact tier rounds the rest once. The k-fold radii are
computed from the input points (not the centred ones), scaled by a power of
two; a value that leaves [2^-1021, 2^1023) in the input's units is computed
again in those units, so it is not rounded a second time when scaled back.

What it covers. The contract is relative to the builder's triangulation, and
that triangulation is the regular triangulation of the input in exact
arithmetic: every predicate is the exact sign on the caller's coordinates and
weights with the heights `|p|^2 - w`, the affine rank is exact, and coplanar
or collinear clouds are triangulated in their own coordinates. The k-fold
builder translates its cloud only by a centre for which every coordinate
difference is exact (the centroid, else the centroid rounded to a multiple of
2^-20, else none), so its triangulations are those of an exact translate of
the input. Ties
on the weighted alpha path are broken by CGAL's rule, so the complex is the
one GUDHI's exact `AlphaComplex` builds. So the values are the alpha values of
the input: on 27 degenerate and near-degenerate clouds the complex, the values
(within a relative 2^-43 of GUDHI's) and the pairs are GUDHI's
(`rust/tda-core/tests/alpha_exact_gudhi.rs`), and the monotonicity repair
raises no exact value on any recorded input. Every triangulation of the test corpora is checked to be
regular in exact rational arithmetic (`exact_reference::check_regular_in`:
oriented cells, locally regular interior facets, a convex boundary, connected
cells, the hidden sites exactly the redundant ones). It does not cover the
Rips, witness, ellipsoid or other builders' values; the Čech family has its own contract (next section). The
Delaunay–Čech and k-fold builders use the same exact triangulations (the
k-fold builder centres its cloud on a rounded centroid first, so its level
triangulations are exact for those coordinates).

Opt-in flattening (`relativeProjectionTolerance`, alpha and Delaunay–Čech, default off).
Only a cloud of full exact rank is considered. In double, on the coordinates
scaled by a power of two: the centroid `c`, the eigenvectors of the
covariance of `p_i - c` (cyclic Jacobi), the projections `t_i` (a line) or
`u_i, v_i` (a plane, tried second) and the distance each point moves; if the
largest is at most `relativeProjectionTolerance` times the extent (`max_i |p_i - c|`), the
builder builds the exact complex of the projected points, rows `[u, v, 0, w]`
(`[t, 0, 0, w]`) for alpha with the weights unchanged, `[u, v]` (`[t]`) for
Delaunay–Čech, and reports `flattened: { rank, maxDistance }`. The contract
above then holds for the projected points, not for the input. For
unweighted input the points move by at most `maxDistance`, so the Čech
filtrations of the two clouds are interleaved by it and every radius-scale
diagram is within bottleneck distance `maxDistance` of the input's (checked
on four clouds, `test/relative_projection_tolerance.test.mjs`); for weighted input no bound
is claimed. `relativeProjectionTolerance: 1e-11` reproduces the decisions of the tolerance
that was always on before the exact triangulation, not its values (another frame).
Tests: `rust/tda-core/tests/alpha_relative_projection_tolerance.rs` (the complex is the
exact complex of the projected rows, regular in exact arithmetic).

K-fold combinatorics. A translation is
used only if every coordinate difference is exact; otherwise the builder
uses a coarser exact translation or the uncentred input. Each order-j site
is represented by `(sum p, j sum |p|^2)` in the lifted space, an exact
positive affine scaling of `(sum p / j, sum |p|^2 / j)`. Filters with input
rounding bounds, exact subset-incidence identities and expansion determinants
decide orientations and lifted signs. The active test
`rounded_centring_is_not_the_mosaic` checks the original 18 integer points,
three one-point deletions, and translated/scaled variants at k = 3 and 4.
The filtration-value contract above is unchanged.

Tests. `rust/tda-core/tests/exact_reference/mod.rs` computes the definition
in rational arithmetic (`num-bigint`, test-only): power spheres by Cramer's
rule on the Gram system, exact Gabriel tests, the sweep and the repair.
`rust/tda-core/tests/filtration_accuracy.rs` checks 4,000 power spheres of 1
to 4 points (uniform, near-flat, far from the origin, lattice, weighted,
heavy weights, scaled by 2^-600 and 2^500, exactly dependent, clustered)
and 12 alpha clouds (uniform, a near-flat sheet, far from the origin, a
lattice subset, FCC, coplanar, collinear weighted, weighted, a thin shell,
scaled by 2^-600 and 2^500) against it, and its ignored `survey` test
reports the error distribution on larger inputs.
`rust/tda-core/tests/subnormal_values.rs` checks the range where the
contract is the nearest double: 3,000 power spheres at scales 2^-545 to
2^-508, 15 alpha clouds from 2^-540 to 2^-512 and the order-k Delaunay mosaic at k = 1
on them, an edge at (1/2 + 2^-56) 2^-1074, and the values or range errors on
400 clouds from 2^-1000 to 2^1000 with weights up to the largest doubles;
`kfold_exact_reference.rs` checks lattices at k = 1 and 2 scaled into the
subnormal range. `alpha_coplanar_gudhi.rs` compares three exactly coplanar
clouds with GUDHI's exact alpha complex.
`alpha_dcech_fixtures.rs`, `alpha_native_recorded.rs`, `alpha_native_gudhi.rs`,
`spheres_native.rs` and `geometry_witness_recorded.rs` check every recorded input
against the reference, and `kfold_exact_reference.rs` the k-fold values.
Measured worst errors against the correctly rounded exact value: 37 ulps
(5.3e-15) on 10,000 uniform points, 55 ulps (7.4e-15) on 100,000, 59 ulps
weighted, 0 on lattices and on the k-fold survey; the filtration order and
the persistence pairs equal those of the exact values on every corpus input.

## Čech and Delaunay–Čech filtration values

Every value of the full Čech complex (`cechComplex`, and
`cechPersistence` above dimension 3) for points in dimension 1 to 4, and of
the Delaunay–Čech complex (`delaunayCechComplex`, and `cechPersistence` in
dimension 1 to 3), is, for the radius `r` of the smallest ball enclosing the
simplex's vertices:

- within 2^-44 relatively of `r` when the nearest double of `r` is in
  [2^-1021, 2^1023);
- that nearest double otherwise, including zero for coincident points
  and representable subnormals;
- never NaN.

A positive radius that rounds to zero or infinity gives a range error.
Rescale points and radius cutoffs by the same factor. The same rule applies
to ellipsoidal Čech radii and ellipsoidal Rips edge values (twice the
contact radius). The range check uses the reported units. For two unit
balls whose centres are 2^-1074 apart, the Rips edge value is 2^-1074
and the Čech radius 2^-1075 rounds to zero.

The full Čech complex keeps a simplex when its value is at most `maxRadius`,
so the complex is the exact one except for simplices whose radius is within
2^-44 of the cutoff.

How (`rust/tda-core/src/geometry/circumball.rs`). The value rule is the one
the builders had (GUDHI's `MEB_filtration.h`): a simplex takes the ball of the
first facet, in a fixed order, whose ball contains the vertex it omits, and
otherwise the ball through all its vertices. Both steps are now exact. The
containment test is a double filter with a proved bound (the ball's centre
and squared radius carry bounds on their errors), and when the filter cannot
decide, an exact sign: in double when every intermediate is an integer below
2^53 on the coordinates' grid, in 768-bit stack integers when the
coordinates span at most 62 bits on that grid, else in exact integers. With
exact tests the second step meets only affinely independent simplices whose
vertices all lie on their smallest ball, whose radius is the circumscribed
radius: `r^2 = N / (4 den)` with `den` the sum of the squared maximal minors
of the differences `v_i = p_i - p_0` and `N` a sum of squares of minors
weighted by `|v_i|^2` (Cauchy–Binet; no Gram elimination). It is computed in
double with an a-priori bound ([25](https://topolab.ai/tda/docs/references/#higham-2002), Lemma 3.3), then refined once (the
residual of the centre's equations on the exact differences with error-free
products and sums, a correction through the same minors, `|x|^2` and its
square root in double-double, rounded once; the refined radius is certified
by the a-priori bound plus its distance to the unrefined one), in
double-double (its square root rounded once) when the
bound does not certify 1.5 2^-44 for `r^2`, and in exact integers with one
rounding of the radius (the exact square root's nearest double) when that
does not either. An edge is `0.5 *
sqrt(|a - b|^2)`, its old value bit for bit, certified while `|a - b|^2` is in
[2^-1000, 2^1000], exact otherwise. The circumscribed ball takes its vertices
in lexicographic order of their coordinates, so values do not depend on the
numbering. One choice among the values the contract allows: where the
circumscribed radius exceeds the largest facet value by no more than their
two error bounds and two ulps, and that facet value is provably within
2^-44 of `r`, the
simplex takes the facet value, so an exact tie of an ideal configuration
that the input's rounding split by less than the arithmetic's error stays a
tie (no class of an ulp or two in the diagram; the ball and its support stay
the simplex's, so containment stays exact). The monotonicity raise keeps a
value within the contract (the exact radii are monotone).

What it covers. Dimension 5 and up keeps the old rule (Welzl's algorithm,
containment with a relative slack of 1e-10): no accuracy is stated there.
The Delaunay–Čech contract is relative to the builder's triangulation (on
near-cospherical input it can differ from the exact Delaunay triangulation;
see the alpha section). The witness complex's values are differences of
squared distances, not radii, and have no stated accuracy.

Tests. `rust/tda-core/tests/exact_ball/mod.rs` computes the smallest
enclosing ball in rational arithmetic (`num-bigint`, test-only), by brute
force over the affinely independent subsets (Cramer's rule on the Gram
system), and the nearest double of its radius by exact comparisons of
squared midpoints. `rust/tda-core/tests/cech_accuracy.rs` checks both
builders on 53 clouds (uniform in 1 to 4 dimensions, near-collinear,
near-cocircular and near-cospherical with noise 1e-12 and 1e-15, a thin
sheet, integer and 0.1-spaced lattices in 2 to 4 dimensions, FCC, 12
integer points on a circle, acute needle triangles, acute simplices in 2 to
4 dimensions with one edge of 2^-513 to 2^-537, clouds at 1e6 and 1e12,
clouds scaled by 2^-1070 to 2^1020 in 2 to 4 dimensions, coordinates up to
2^1023 in magnitude): every value, the full Čech complex at the cutoff
(every simplex all of whose allowed values are at most the cutoff, and only
simplices with some allowed value at most it), and the diagram within 2^-44
in the bottleneck distance of the logarithms of the values where the pairs
differ from those of the exact values' nearest doubles (the stability
theorem's guarantee). `cech_dcech_recorded.rs` (every recorded full Čech
and Delaunay–Čech value, 171,319) and `alpha_dcech_fixtures.rs`
(1,650 Delaunay–Čech cases) check against the reference live.
`typical_values_are_within_an_ulp_or_so` requires, on uniform clouds in 1D
to 4D and noisy tori in 3D and 4D through both builders, a median of at most
1 ulp from the exact radius's nearest double and a worst of at most 4, and
`the_readme_circle_dies_at_one` the manual's circle example. Measured: at
most 2 ulps over the corpus and its larger clouds, at most 1 ulp on the
1,919,522 Delaunay–Čech values of the benchmark inputs of
`recorded_alpha_native.tsv` (90% of them the nearest double itself; the C++
values at most 4 ulps); the pairs equal those of the exact values' nearest
doubles on every corpus cloud but one (the 0.1-spaced 3^3 lattice, full
Čech, where exact radii are closer than an ulp; its diagram is within the
bound).

## Persistence and pair identity

The module's `getPersistentPairs` binding (internal, not part of the public
API; the pair-identity tests call it) returns the actual birth/death
simplices of the pairing of the documented index filtration (value, dimension, lexicographic on the increasing vertex lists; dimension 0 by
the elder rule), computed by this package's reducer. A death with infinite filtration has no death
simplex. Returned vertices are sorted. Pairing can depend on the simplex
ordering when filtrations tie; it does not identify a unique representative
cycle. The test corpus compares dimensions and bar lengths against
`gudhi.SimplexTree.persistence_pairs()` on 72 cases over fields 2, 3 and 11,
including ties, implicit faces, empty input and nearby filtration values, and
the simplex identities against a plain column reduction of the same index
filtration; most pairings are GUDHI's own, the others differ only in which of
two equally valued simplices is paired.

Ordinary simplex persistence, cubical top-cell persistence and 2D vertex
lower-star persistence use different constructions. Every complex and diagram
carries the quantity its values measure as `scale`. Alpha uses squared radii
(`'squaredRadius'`); Rips uses edge length (`'edgeLength'`); Čech and
Delaunay–Čech use the radius (`'radius'`); the Rips-type ellipsoid complex uses
twice the touch radius (`'edgeLength'`), the ellipsoidal Čech complex the
intersection radius itself (`'radius'`).
The zigzag engine uses F2; 2D cubical persistence (T and V) does not depend
on the field. Every function that takes `coeff` accepts any prime from 2 to
2^31 − 1. Compare constructions, units, coefficient fields, top-dimensional and
essential bars explicitly when using another package.

## Persistence vineyards

| API family | Current independent evidence | Boundary of the claim |
|---|---|---|
| Persistence vineyards (`vineyard`, `cubicalVineyard`, `ripsVineyard`) | GUDHI 3.12 (`SimplexTree`, `CubicalComplex` with `top_dimensional_cells` at frames and linearly interpolated `all_cells` between frames, `RipsComplex` on each cloud and `SimplexTree` on the shared flag complex between frames) on 30 seeded inputs: 10 simplicial (interleaved dimensions, ties, RP² 2-torsion and M(Z/3, 1) 3-torsion), 10 cubical (1D to 3D, ties, non-square grids and a 3D cavity) and 10 moving point clouds (2D to 4D, infinite and finite `maxEdgeLength`), over Z/2 and Z/3. At every integer frame (178 frame-field checks), evaluated vines (`death > birth`, essential classes included) match GUDHI's per-dimension pair multisets exactly; at interpolated times `m + 0.25`, `m + 0.5`, `m + 0.75` between consecutive frames (354 checks), every pair matches within a **relative** tolerance of `1e-12 * max(1, \|value\|)` (largest measured differences: `1.42e-14` absolute / `6.54e-15` relative simplicial, `1.78e-15` / `6.66e-16` cubical, `8.88e-16` / `3.17e-16` Rips). Committed in `test/fixtures/vineyard_gudhi/gudhi_oracle.json`, checked by `test/vineyard_gudhi.test.mjs`, and regenerated live by `scripts/check_python_oracles.py`. Rust tests (`rust/tda-core/tests/vineyard.rs`) also verify the maintained `D = RU` decomposition and pairing against the from-scratch reducer after every transposition. | Validates per-dimension persistence diagrams (`death > birth`, essential classes included) along per-simplex / per-cell straight-line homotopies over Z/2 and Z/3; between frames, `cubicalVineyard` interpolates cell values rather than pixel values and `ripsVineyard` interpolates simplex Rips values rather than point positions. Crossing times are computed in double precision, so simultaneous or near-simultaneous crossings can transpose in either order and vine identities across exact ties are not uniquely determined by diagrams alone. Representative cycles are validated internally (`test/vineyard.test.mjs`), not against an independent cycle oracle. |

## Two-parameter persistence

| API family | Current independent evidence | Boundary of the claim |
|---|---|---|
| Minimal presentations, `bigradedBetti`, `barcode` | Rust tests (`rust/tda-core/src/two_parameter/tests.rs`) against the definitions on random bifiltered complexes and function-Rips and degree-Rips bifiltrations: the Hilbert function against ranks of boundary matrices at every grid point, and every barcode along a line against the crate's one-parameter reducer on the pushed filtration, on random lines and on lines through grid points. The presentations' grades match RIVET's, 2pac's and mpfree's (`benchmarks/two_parameter/compare.py`). A line given by an angle or a direction is built by the crate's `Line::from_angle` or `Line::new` for the npm and Python packages: their barcodes and lines equal the crate's bit for bit on 34 lines and three modules (`test/fixtures/two_parameter_lines`, written by `rust/tda-core/tests/two_parameter_lines.rs`; `test/two_parameter_lines.test.mjs`, `python/tests/test_oracle.py`). | Z/2 only. Pushes are computed in double precision: when a line passes through a point `(x of one grade, y of another)`, two pushes equal on paper can differ by a rounding error, which shows as a bar of that length. |
| `augmentedArrangement` (`@topolab/tda/experimental`) | Its barcodes equal `barcode`'s on random lines, on horizontal, vertical, 45° and other lines through every anchor, at scales 2^600 and 2^-400, and on lines outside the exact range (Rust tests). On 2026-11-28 they agreed with RIVET 1.1.0's `--barcodes` on 29,600 of 29,600 lines (`benchmarks/two_parameter/rivet_fibered.py`: integer metric spaces, uncoarsened and coarsened). The vineyard updates are checked against a fresh reduction after every transposition. | The cells and their order come from exact signs (expansion arithmetic) on the grades; a build is refused when the grades span more than about 2^1500 between the largest grade and the finest bit over both axes. A query line's side of each anchor is exact when its point and direction stay in that range, and computed in double precision otherwise. |
| `parseRivetInput`, `rivetPresentation`, `firepPresentation` | On 2026-11-30 the Betti numbers equalled RIVET 1.1.0's `--betti` on 1,199 of 1,199 random files (`metric_fn`, `metric`, `bifiltration` with one grade or several a simplex, `firep`, and point clouds and metric spaces with `balldensity`, `gaussian` and `eccentricity`, given or default parameters; degrees 0 and 1; `benchmarks/two_parameter/rivet_inputs.mjs`) to a relative 1e-6, and on 2026-12-01 on 1,200 of 1,200 such files with `--xbins`, `--ybins` and `--homology` among them; RIVET's own sample input files are compared by `benchmarks/two_parameter/rivet_samples.mjs`, to a relative 2e-6; the parser (the Rust crate's, `rust/tda-core/src/two_parameter/rivet.rs`, which reads the files for the npm and Python packages) is checked on every example file of RIVET's input documentation (its Rust tests and `test/rivet_input.test.mjs`). | The built-in functions are computed in double precision; RIVET computes them partly in single precision, so values agree to about 1e-7 and a tie in one program can be two values in the other. Where RIVET 1.1.0 departs from its documentation (`--function` ignored inside `points` and `metric` files, `gaussian` by increasing value on files with values, the eccentricity exponent truncated to an integer) the documentation is followed. Numbers are read as the nearest double, as JavaScript reads decimals; RIVET reads them as exact rationals, so grades in the file that differ by less than a double's precision are equal here. RIVET computes the distances of a point cloud to 7 significant digits (cut, not rounded), so modules of point clouds can differ where two distances agree to 7 digits or a distance is within that of a grid value. |
| `coarsenPresentation` | Coarsening a presentation gives the module of the bifiltration with every grade rounded up (Betti numbers and Hilbert function, 300 random complexes, Rust tests); with RIVET's grids its arrangements' barcodes agree with RIVET's at 5, 12 and 30 bins. | A grade is compared with the grid exactly, the grade, the range and the number of bins each as the shortest decimal that reads as it, as RIVET compares the exact rationals of its input's decimals; the grid values themselves are doubles (`lo + k (hi - lo) / bins`), within rounding of RIVET's rationals. A double that is not the shortest form of the decimal written in a file (a decimal of more than 17 significant digits) is compared as its own shortest decimal. |

## Diagram distances

`diagramWasserstein(D, E, { order, internalP })` and `diagramBottleneck(D, E)`
each take the pairs of one homology dimension (`D.pairs[k]`, `[birth, death,
…]`) and return the distance and an optimal matching. They return what the
functions of the same names in `@topolab/ot` return, with the same checks and
messages.

Wasserstein is exact: the transport problem with the
diagonal as one extra node on each side, solved by ot-core's network simplex. The
ground metric is `L_internalP`, default `Infinity`. `order` is required, finite and at least 1; `order:
Infinity` is refused (the bottleneck distance is `diagramBottleneck`). The result is the q-Wasserstein distance with ground norm p. The 1/q power has already been applied. Tests compare it with the
independent exact SciPy assignment value at 1e-12 relative on 24 diagram
pairs, and (`rust/tda-core/tests/distances.rs`) with GUDHI 3.12 + POT's exact solver on
ot-wasm's fixture and with a brute force over partial matchings. The solver builds the dense
(n + 1) x (m + 1) cost matrix, which is limited to 16,777,216 entries: a
larger problem is refused with a `RangeError` before any allocation (section
"Diagram Wasserstein memory budget"), and an accepted one may still exhaust
the module's memory on a small device (`TOO_LARGE`). Essential points are matched among their own
kind (death `Infinity`; birth `-Infinity`; both); differing counts give
`Infinity`. Pairs that are not persistence pairs (NaN, death below birth, a
birth of +Infinity, a death of -Infinity) are refused with a `RangeError` by
both functions.

## Experimental geometry and inverse persistence

| API family | Current independent evidence | Boundary of the claim |
|---|---|---|
| Zigzag, on operation indices and on values | 24 Dionysus 2.2.3 sequences with 80 operations each, including actual removal and reinsertion; both forms of `zigzagPersistence`'s result (`indexPairs`, and `pairs` when every operation has a value) compare full intervals | F2, valid face/coface operations (others are refused); this adds a deletion oracle to the older insert-only GUDHI fixture |
| Ellipsoid Čech | Independent NumPy PCA; SciPy constrained minimax primal points and independently fitted dual certificates on all 336 simplices in six 2D/3D complexes; 90 edges also compare to Ellphi 0.1.2 | Numerical radii, ambient dimension 2/3 and shipped size limits; the nerve differs from the ellipsoid flag construction |
| Ellipsoid flag | All 336 simplices in the same six complexes compare to exhaustive flag expansion of the fresh Ellphi pair births | Pairwise-intersection flag, not a nerve; PCA is compared by shape matrix because frame signs are nonunique |
| Wing flag complex | GEOS/Shapely polygon intersections for 60 pairs, bisection births and exhaustive flag expansion for 224 simplices in four complexes | Supplied normals, 2D; these comparisons do not validate a normal estimator or a nerve lemma |
| Delaunay–Čech, and Čech persistence for points in dimension 1-3 | The full Čech complex of the same points: the same diagram below `maxSimplexDim`, value bits included, on 213 seeded runs and 54 exactly degenerate ones (lattices, repeated, collinear and coplanar points); GUDHI 3.12 `DelaunayCechComplex` (`exact` and `fast`) on 18 inputs: the same pairs per dimension, values within an **absolute** 1e-13 times the cloud's extent (the largest coordinate range; 8.4e-15 measured) | Radii, not squared; inputs whose ties double precision cannot represent agree to a few ulps (4 measured), not bit for bit; on lattices the triangulation may differ from CGAL's and keeps flat hull cells |
| Fixed-k cover | 12 fresh cases, n=7/8, k=1/2/3, every simplex mapped to an independently computed rhomboidtiling cell and filtration | Unweighted 3D fixed-k slice; existing degeneracy and enumeration limits remain |
| Volume-optimal merge tree | Fresh HomCloud 5.4.0 LP results for four fixtures; exhaustive F2 filling-chain minimization on 12 convex polygon triangulations; closure and invalid-input tests | Codimension-one merge tree [35](https://topolab.ai/tda/docs/references/#obayashi-2018) on convex triangulations; not general-dimensional LP optimization |

The ellipsoid reference accepts a SciPy iterate only when its finite primal
upper bound and independent dual lower bound close to the stated tolerance.
Optimizer status alone is insufficient: ten solves reported non-success but
had valid narrow certificates, and their count is printed. Squared radii
derived from the reported births are compared using a 6e-6 relative allowance, reflecting
the implementation's numerical enclosure and floating-point slack. Corrupted
higher-simplex births and an empty verification payload must fail.

Volume inputs reject missing faces, reversed face filtration, or simplices
above the ambient dimension `dim + 1`; duplicate simplices use their earliest
birth. Vertex indices alone cannot prove a geometric embedding is convex. The
caller must satisfy that precondition. `dim` must be a non-negative integer.

## Reproduce against fresh references

Normal `npm test` uses deterministic fixtures and requires built `dist/`.
Fresh references are generated in temporary directories and do not overwrite
those fixtures:

```sh
python -m pip install -r scripts/requirements-oracles.txt
python scripts/check_python_oracles.py

# Extended geometry, HomCloud (requires CBC), and external fixed-k reference:
python -m pip install -r scripts/requirements-oracles-extended.txt
python scripts/prepare_rhomboid_oracle.py --work-dir /tmp/new-rhomboid-oracle
python scripts/check_python_oracles.py --extended --rhomboid /tmp/new-rhomboid-oracle/oracle
```

On Homebrew, pass `--prefix /opt/homebrew` to the reference build helper.
HomCloud's source build needs CGAL/Boost/GMP/MPFR headers and libraries; its LP
runner needs CBC on PATH. The helper pins rhomboidtiling commit
`87d13fd2523be67d96d4da1ac708014fb84a446d`, applies upstream's documented modern
CGAL aliases, and prints 17 significant digits. It changes no rhomboid algorithm
and records compiler/CGAL provenance outside this checkout.

The manual CI `oracle-check` job runs these fresh comparisons after downloading
that run's built WASM.
The Python reference is GUDHI 3.12.0.

References: [GUDHI SimplexTree](https://gudhi.inria.fr/python/latest/simplex_tree_ref.html),
[Dionysus API](https://www.mrzv.org/software/dionysus2/API.html),
[rhomboidtiling](https://github.com/geoo89/rhomboidtiling).

## Diagram Wasserstein memory budget

The dense finite-point problem requires `(n + 1) * (m + 1)` cost entries.
At most 16,777,216 entries are accepted (128 MiB of f64 costs, plus solver
workspace). Larger requests throw `RangeError` before the matrix allocation.
Essential-only and one-sided diagrams do not allocate that matrix and are
not subject to this dense limit. Exactness is unchanged for accepted inputs.
This is a fixed memory budget, not a promise that all accepted inputs fit on
every device; use `unload()` to release an instance's high-water memory.

The rank-one weighted alpha lower hull uses expansions only in a conservative
safe range and exact integers otherwise. Values still use the original inputs
and the power-sphere accuracy contract; no rounded coordinate normalization
is introduced. Nonzero weights scaled by s squared must themselves remain
representable for a homogeneous scaling comparison to describe the same input.

## WebAssembly allocation failure and recovery

Every engine call is guarded, including main-module, ladder and
CPU preprocessing calls used by WebGPU where those modules are present.
A wasm-only global allocator delegates to Rust's current `System` allocator.
On a null allocation or realloc it writes requested bytes, alignment, function
id, current large-stage id and committed wasm pages into a fixed static record before Rust aborts with
`unreachable`. No string or heap allocation is needed to write the record.
Core numerical algorithms retain their ordinary allocations.

The JavaScript call boundary reads that record from the trapped instance,
replaces the instance synchronously using its already compiled
`WebAssembly.Module`, and throws `RangeError` with `code: 'TOO_LARGE'`.
Recovery does not fetch or compile the module again. The next small call works
without `load()`. A trap with an empty allocation record is an internal `Error`
with the original `WebAssembly.RuntimeError` as its cause, after recovery.
Prepared complexes and all raw instance handles become invalid; old finalizers
cannot free pointers in the replacement instance. Already copied results survive.

`CapacityError.details` includes `function`, `phase`, `requestedBytes`, `input`,
`parameters`, `memoryBytes`, `committedBytes`, `inUseBytes`, `limitBytes`, `declaredMaxBytes` and
`allocationLimitBytes`. Recorded allocator failures additionally give `alignment`,
`functionId`, `phaseId` and `recoveryMilliseconds`. Phase `allocator` means the
precise internal structure is unknown. `requestedBytes` is the requested total
buffer capacity, including on realloc. `memoryBytes` and `committedBytes` are
committed linear memory, including freed allocator space; live usage is unknown,
so `inUseBytes` is `null`. The error states both the module maximum and, when
relevant, the wasm32 per-allocation ceiling (`isize::MAX`, 2,147,483,647 bytes).

On a recorded allocator refusal below the declared maximum, when the request
still fits the remaining declared address space, `limitBytes` is the memory size
reached and `declaredMaxBytes` remains the module maximum. Fit estimates use the
reached size. The message says, for example, `this browser refused to grow
WebAssembly memory beyond 2.00 GiB (declared maximum 4.00 GiB)`. Reached pages
are an observed retry budget, not an exact permanent host ceiling. Layout
capacity refusals and JavaScript result-copy errors do not establish a lower
WebAssembly limit; their `limitBytes` remains the declared maximum.

Input-copy reservations and checked result-copy failures can throw the same
error without replacing the instance. Messages use binary sizes such as
`1.00 GiB requested; 1.00 GiB committed (live usage unknown) of a 4.00 GiB maximum`;
exact byte counts remain in details. Large-stage entry stores one phase id;
examples include `edge list`, `coboundary columns`, `Delaunay triangulation`,
`filtration`, `boundary matrix`, `cost matrix` and `transport plan`.

Where a scaling model is available, `details.estimatedMaxInput` is a rounded-down
fresh-instance estimate, labelled by `estimateUnit` and (for grids/matrices)
`estimatedInputShape`. `estimateMethod` states the scaling law, failed-request scaling,
working-set allowance and exclusions. `capacityReference`, when present, is the
measured capacity-benchmark success for the explicitly labelled uniform-data parameters.
It is not a universal input limit. Discard retained handles before retrying;
fragmentation and later data-dependent reductions can lower capacity. Tests
actually execute every offered estimate in a real 64 MiB variant. Data-dependent
geometry, finite-threshold Rips and reductions without a fixed storage model
omit whole-input estimates and give the reason. A single-buffer ceiling in
`capacityEstimate` remains distinct from this estimate. See
[FIT_ESTIMATES.md](FIT_ESTIMATES.md) for the per-export laws and omissions.

Native Rust allocation failure follows the OS: infallible allocation failure
aborts the process, and the OS may kill it. Existing fallible `Result` refusals
remain where already present; there is no package-wide native recovery promise.
Native builds have no wasm32 address-space limit. This contract covers a live
JavaScript host and WebAssembly memory exhaustion. It cannot recover an OS kill,
a JavaScript engine terminating on host heap exhaustion, or failure to allocate
even the replacement instance and its JavaScript error object. JS-only input
materialization and GPU device-memory errors retain their existing contracts.
The wasm allocator record is for single-threaded, unshared-memory builds.


### Checked WebAssembly capacity overflow

Large up-front vector reservations, repeated buffers, resizes and known-length
collections check their byte count before Rust constructs a wasm32 Layout.
The arithmetic is wide before multiplication or narrowing. A refusal records
requested bytes, alignment, phase and committed pages without allocating, then
uses the existing instance-recovery path. It reports `RangeError` with
`code: 'TOO_LARGE'`, `details.capacityOverflow: true`, and the single-allocation
ceiling of 2,147,483,647 bytes as `limitBytes` (or a lower declared module maximum).
`declaredMaxBytes` still identifies the module maximum. Amortized reserves also
check the capacity Vec would request after doubling. A buffer that grows past
that ceiling where the package does not check its expansion is refused by Rust's
standard library before any allocation, without its size. A panic hook in the
main and ladder modules records it, and it is reported the same way, with
`details.capacityOverflow: true` and `requestedBytes` 2,147,483,648, the
smallest size refused; the message says `at least 2.00 GiB requested`. Unknown
traps with neither record remain internal errors. Existing native allocation
calls and numerical fixtures are unchanged; native infallible OOM may still
abort.

The checked ceiling describes one buffer, not the whole live working set.
Geometry and zigzag still omit whole-input fit estimates because their later
allocations depend on the data. A live JS host and memory for recovery are still
required; this does not promise survival of host heap termination or an OS kill.

`zigzagPersistence` also accepts `{ records: Float64Array, withValues?: boolean }`.
Each operation is `[kind, cell, dim, value, boundaryLength, ...boundary]`, where
kind 0 inserts and kind 1 removes (removals use dimension 0 and no boundary).
`withValues` defaults to false. The Rust engine applies the same validation and
returns the same pairs as the object form. The wrapper scans headers with constant
JS heap space and passes the typed array directly to the binding; it does not
expand operation or boundary objects. Generate large packed inputs directly.
The object form refuses with `TOO_LARGE` before allocating its extra packed
record copy when even the five-field-per-operation lower bound exceeds a
conservative 1 GiB JavaScript conversion budget. `details.phase` is
`input-conversion`, `requestedBytes` is that lower bound, and `limitBytes`
is the policy budget, not a measured host heap ceiling. Generate large
packed inputs directly; construction of caller-owned objects can itself
exhaust the host heap before the API is called.

With the 4 GiB check's exact inputs, 16,777,216 weighted 3D alpha points now refuse the
3,758,096,384-byte Delaunay cell buffer as `TOO_LARGE`. The 8,388,608-vertex
zigzag path also refuses with `TOO_LARGE` when passed as packed records, without
the 4 GiB check's caller-side unpacking. Node 24, Chrome and Playwright WebKit checks
verify both refusals and a working next small call. These are behavior checks,
not a new capacity sweep or a physical-device claim; the tables of the 4 GiB check retain
their historical input form and measurements.
