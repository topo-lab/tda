---
title: Numerical contracts
description: What each computed value is guaranteed to be, on which platforms the guarantees were checked, and which references they were checked against.
---

These contracts describe the current source and built package. Passing a finite corpus establishes agreement on those cases; it does not establish correctness for every input. Experimental status remains attached to the named APIs (see [Stability](/#stability)).

Tolerances are of three kinds, and each is named where it is given: **relative** (a fraction of the exact or reference value, or of its ulp), **absolute** (the difference itself, in the units of the values, usually scaled by the extent of the input), and **bit for bit**.

## Platforms the contracts were tested on

Every statement below that two runs give the same bits (Node and browsers, the module and a recorded oracle, the module in a Linux container) was checked on **one physical machine, an Apple M2 Ultra (macOS, arm64)**, and on what runs on it:

- Node 22 and 24;
- Chrome (Chrome for Testing and installed Chrome), Edge, and Playwright's Firefox and WebKit, each loading the module directly and bundled by Vite, esbuild and webpack;
- real Safari on macOS and Safari in the iOS 27.1 **Simulator**;
- a linux/amd64 container, which Docker Desktop runs on this machine through Rosetta for Linux (the browser pages of the browser suite were run there on 2026-10-17, 18 of 18 agreeing with Node).

**Not tested:** Windows, native Linux x86-64 hardware, Android, and physical iPhones and iPads. The browser versions are those current on the test machine in October 2026; the minimum versions on the [Overview](/#platforms) follow from the WebAssembly features the module needs and were not tested. A result that matters on another platform should be checked there.

## Filtration monotonicity

Every builder returns a non-decreasing filtration: no face is valued above a coface, so `persistence` (which stays strict, and refuses a non-monotone complex supplied by the caller) accepts every builder's output as built. Where rounding would put a face above a coface (equal exact values computed from different point subsets, on input whose ties double precision cannot represent), the builder raises the coface to its faces' values; a face is never lowered.

A raised value is within a few ulps of the exact smallest-enclosing-ball radius (at most 7 ulps measured over the symmetric test corpus; only the full Čech builder needs the raise), and within the Čech family's accuracy contract in dimension 1 to 4 (below). A simplex whose minimal ball is a face's ball takes that face's value bit for bit; the containment test that decides it is exact.

## Alpha and k-fold filtration values

Every filtration value of the alpha complex (weighted or not, every affine rank) and of the k-fold cover is:

- within 2^-44 relatively (at most 512 ulps) of the exact value the definition gives on the builder's simplices: the squared radius of the power sphere of the simplex's weighted vertices, or the value a coface copies to a facet that is not Gabriel, the minimum over cofaces and the monotonicity repair applied to those exact values;
- the nearest double, rounded once, when that value is outside the normal range (subnormals and zero of either sign included), `+Infinity` or `-Infinity` beyond the double range;
- never NaN.

K-fold finite radii are never clipped to a bounding-box threshold. Simplices whose points have no common orthogonal sphere (affinely dependent with inconsistent weights, such as three collinear points of weight 0), and those all of whose cofaces are such simplices, are not in the alpha complex and are left out.

**How.** Each squared radius is computed in double from closed forms with an a-priori error bound (the absolute-value programs of [@higham-2002, Lemma 3.3], plus an absolute term for underflow); when the bound does not certify 2^-44, in double-double ([@joldes-muller-and-popescu-2017], unit 2^-100); when that does not either, in exact integer arithmetic with a correctly rounded quotient. Every Gabriel test (the sign of a power distance) is a double filter with a proved bound, decided exactly when the filter cannot.

**What it covers.** The contract is relative to the builder's triangulation, and that triangulation is the regular triangulation of the input in exact arithmetic: every predicate is the exact sign on the caller's coordinates and weights with the heights |p|² − w, the affine rank is exact, and coplanar or collinear clouds are triangulated in their own coordinates. Ties on the weighted alpha path are broken by CGAL's rule, so the complex is the one GUDHI's exact `AlphaComplex` builds. On 27 degenerate and near-degenerate clouds the complex, the values (within a relative 2^-43 of GUDHI's) and the pairs are GUDHI's, and the monotonicity repair raises no exact value on any recorded input. Every triangulation of the test corpora is checked to be regular in exact rational arithmetic. The contract does not cover the Rips, witness, ellipsoid or other builders' values. The Delaunay–Čech and k-fold builders use the same exact triangulations. The k-fold builder translates its cloud only by a centre for which every coordinate difference is exact (the centroid, else the centroid rounded to a multiple of 2^-20, else none), so its level triangulations are those of an exact translate of the input.

**Measured.** Worst errors against the correctly rounded exact value: 37 ulps (5.3e-15) on 10,000 uniform points, 55 ulps (7.4e-15) on 100,000, 59 ulps weighted, 0 on lattices and on the k-fold survey. The filtration order and the persistence pairs equal those of the exact values on every corpus input. The checks cover 4,000 power spheres of 1 to 4 points (uniform, near-flat, far from the origin, lattice, weighted, heavy weights, scaled by 2^-600 and 2^500, exactly dependent, clustered), 12 alpha clouds against a rational-arithmetic reference, the subnormal range (3,000 power spheres at scales 2^-545 to 2^-508, 15 alpha clouds from 2^-540 to 2^-512), and no NaN on 400 clouds from 2^-1000 to 2^1000 with weights up to the largest doubles.

### Opt-in flattening

`flatTolerance` (alpha and Delaunay–Čech, default off) considers only a cloud of full exact rank. In double, on the coordinates scaled by a power of two: the centroid c, the eigenvectors of the covariance of pᵢ − c, the projections onto a line (tried first) or a plane, and the distance each point moves. If the largest is at most `flatTolerance` times the extent (maxᵢ |pᵢ − c|), the builder builds the exact complex of the projected points, with the weights unchanged, and reports `flattened: { rank, maxDistance }`. The contract above then holds for the projected points, not for the input. For unweighted input the points move by at most `maxDistance`, so the Čech filtrations of the two clouds are interleaved by it and every radius-scale diagram is within bottleneck distance `maxDistance` of the input's (alpha's squared radii: a pair at radius r moves by at most 2 r `maxDistance` + `maxDistance`²); for weighted input no bound is claimed. See [Alpha complex](/guides/alpha-complex/).

## Čech and Delaunay–Čech filtration values

Every value of the full Čech complex (`cechComplex`, and `cechPersistence` above dimension 3) for points in dimension 1 to 4, and of the Delaunay–Čech complex (`delaunayCechComplex`, and `cechPersistence` in dimension 1 to 3), is, for the radius r of the smallest ball enclosing the simplex's vertices:

- within 2^-44 relatively of r when the nearest double of r is in [2^-1021, 2^1023);
- that nearest double otherwise (0 for coincident points, subnormals, `+Infinity` beyond the double range);
- never NaN.

The full Čech complex keeps a simplex when its value is at most `maxRadius`, so the complex is the exact one except for simplices whose radius is within 2^-44 of the cutoff.

**How.** The value rule is GUDHI's `MEB_filtration.h`: a simplex takes the ball of the first facet, in a fixed order, whose ball contains the vertex it omits, and otherwise the ball through all its vertices. Both steps are exact. The containment test is a double filter with a proved bound and, when the filter cannot decide, an exact sign. With exact tests the second step meets only affinely independent simplices whose vertices all lie on their smallest ball, whose radius is the circumscribed radius, computed in double with an a-priori bound, refined once, then in double-double and finally in exact integers with one rounding when the bound does not certify it. An edge is 0.5 · √(|a − b|²). The circumscribed ball takes its vertices in lexicographic order of their coordinates, so values do not depend on the numbering. Where the circumscribed radius exceeds the largest facet value by no more than their two error bounds and two ulps, and that facet value is provably within 2^-44 of r, the simplex takes the facet value, so an exact tie that the input's rounding split by less than the arithmetic's error stays a tie.

**What it covers.** Dimension 5 and up keeps the smallest-enclosing-ball algorithm [@welzl-1991] with containment at a relative slack of 1e-10: no accuracy is stated there. The Delaunay–Čech contract is relative to the builder's triangulation (on near-cospherical input it can differ from the exact Delaunay triangulation). The witness complex's values are differences of squared distances, not radii, and have no stated accuracy.

**Measured.** Both builders are checked on 50 clouds (uniform in 1 to 4 dimensions, near-collinear, near-cocircular and near-cospherical with noise 1e-12 and 1e-15, a thin sheet, integer and 0.1-spaced lattices in 2 to 4 dimensions, FCC, 12 integer points on a circle, acute needle triangles, clouds at 1e6 and 1e12, clouds scaled by 2^-1070 to 2^1020, coordinates up to 2^1023 in magnitude) against a smallest enclosing ball computed in rational arithmetic: every value, the full Čech complex at the cutoff, and the diagram within 2^-44 in the bottleneck distance of the logarithms of the values where the pairs differ from those of the exact values' nearest doubles. Measured: at most 2 ulps over the corpus and its larger clouds, at most 1 ulp on the 1,919,522 Delaunay–Čech values of the benchmark inputs (90% of them the nearest double itself). The pairs equal those of the exact values' nearest doubles on every corpus cloud but one (the 0.1-spaced 3³ lattice, full Čech, where exact radii are closer than an ulp; its diagram is within the bound).

## Persistence and pair identity

The pairing is that of the documented index filtration (value, dimension, lexicographic on the increasing vertex lists; dimension 0 by the elder rule), computed by the reducer of the Rust core. A death with infinite filtration has no death simplex. Pairing can depend on the simplex ordering when filtrations tie; it does not identify a unique representative cycle. The test corpus compares dimensions and lengths (death − birth) against `gudhi.SimplexTree.persistence_pairs()` on 72 cases over fields 2, 3 and 11, including ties, implicit faces, empty input and nearby filtration values, and the simplex identities against a plain column reduction of the same index filtration; most pairings are GUDHI's own, the others differ only in which of two equally valued simplices is paired.

Ordinary simplex persistence, cubical top-cell persistence and 2D vertex lower-star persistence use different constructions. Every complex and diagram carries the quantity its values measure as `scale` (see [Filtrations and scales](/concepts/filtrations-and-scales/#scales-and-cutoffs)): alpha uses squared radii, Rips edge length, Čech and Delaunay–Čech the radius, the Rips-type ellipsoid complex twice the touch radius (`'edgeLength'`), the ellipsoidal Čech complex the intersection radius itself (`'radius'`). The zigzag engine uses Z/2; 2D cubical persistence (T and V) does not depend on the field. Compare constructions, units, coefficient fields, top-dimensional and essential bars explicitly when comparing with another package.

## Persistence vineyards

| API family | Independent evidence | Boundary of the claim |
|---|---|---|
| Persistence vineyards (`vineyard`, `cubicalVineyard`, `ripsVineyard`) | GUDHI 3.12 (`SimplexTree`, `CubicalComplex` with `top_dimensional_cells` at frames and linearly interpolated `all_cells` between frames, `RipsComplex` on each cloud and `SimplexTree` on the shared flag complex between frames) on 30 seeded inputs: 10 simplicial (interleaved dimensions, ties, RP² 2-torsion and M(Z/3, 1) 3-torsion), 10 cubical (1D to 3D, ties, non-square grids and a 3D cavity) and 10 moving point clouds (2D to 4D, infinite and finite `maxEdgeLength`), over Z/2 and Z/3. At every integer frame (178 frame-field checks), evaluated vines (`death > birth`, essential classes included) match GUDHI's per-dimension pair multisets exactly; at interpolated times `m + 0.25`, `m + 0.5`, `m + 0.75` between consecutive frames (354 checks), every pair matches within a **relative** tolerance of `1e-12 * max(1, \|value\|)` (largest measured differences: `1.42e-14` absolute / `6.54e-15` relative simplicial, `1.78e-15` / `6.66e-16` cubical, `8.88e-16` / `3.17e-16` Rips). Checked against committed fixtures in the test suite and regenerated live in the oracle check. Rust tests also verify the maintained D = RU decomposition and pairing against the from-scratch reducer after every transposition. | Validates per-dimension persistence diagrams (`death > birth`, essential classes included) along per-simplex / per-cell straight-line homotopies over Z/2 and Z/3; between frames, `cubicalVineyard` interpolates cell values rather than pixel values and `ripsVineyard` interpolates simplex Rips values rather than point positions. Crossing times are computed in double precision, so simultaneous or near-simultaneous crossings can transpose in either order and vine identities across exact ties are not uniquely determined by diagrams alone. Representative cycles are validated internally, not against an independent cycle oracle. |

## Diagram distances

`diagramWasserstein(D, E, { order, internalP })` and `diagramBottleneck(D, E)` each take the pairs of one homology dimension (`D.pairs[k]`) and return the distance and an optimal matching. They return what the functions of the same names in `@topolab/ot` return, with the same checks and messages.

The Wasserstein distance is exact: the transport problem with the diagonal as one extra node on each side, solved by a network simplex. The ground metric is L_internalP, default `Infinity`. `order`, the order q, is required, finite and at least 1; `order: Infinity` is refused (the bottleneck distance is `diagramBottleneck`). The result is the rooted q-distance, not its q-th power. Distances between points and to the diagonal are computed without overflow or underflow wherever they are representable; the distance is returned only when the powers it is summed from are: a distance to the power `order` that overflows, or a sum of powers below 2⁻⁹⁴⁰ while the diagrams differ, throws a `RangeError` that says which (scale the diagrams down or up, or lower `order`). Tests compare it with an independent exact SciPy assignment value at 1e-12 relative on 24 diagram pairs, and with GUDHI 3.12 + POT's exact solver and a brute force over partial matchings.

The solver builds the dense (n + 1) × (m + 1) cost matrix, limited to 16,777,216 entries (128 MiB of f64 costs, plus solver workspace): a larger problem is refused before any allocation with a `RangeError` whose message starts with `input too large:`, and an accepted one may still exhaust the module's memory on a small device (`TOO_LARGE`). Essential-only and one-sided diagrams do not allocate that matrix. Essential points are matched among their own kind (death `Infinity`; birth `-Infinity`; both); differing counts give `Infinity`. Pairs that are not persistence pairs (NaN, death below birth, a birth of `+Infinity`, a death of `-Infinity`) are refused with a `RangeError` by both functions. See [Diagram distances](/guides/diagram-distances/).

## Experimental geometry and inverse persistence

| API family | Independent evidence | Boundary of the claim |
|---|---|---|
| Zigzag, on operation indices and on values | 24 Dionysus 2.2.3 sequences with 80 operations each, including actual removal and reinsertion; both forms of the result (`indexPairs`, and `pairs` when every operation has a value) compare full intervals | Z/2, valid face and coface operations (others are refused) |
| Ellipsoid Čech | Independent NumPy PCA; SciPy constrained minimax primal points and independently fitted dual certificates on all 336 simplices in six 2D and 3D complexes; 90 edges also compare to Ellphi 0.1.2 | Numerical radii, ambient dimension 2 or 3 and shipped size limits; the nerve differs from the ellipsoid flag construction |
| Ellipsoid flag | All 336 simplices in the same six complexes compare to exhaustive flag expansion of the fresh Ellphi pair births | Pairwise-intersection flag, not a nerve; PCA is compared by shape matrix because frame signs are not unique |
| Wing flag complex | GEOS/Shapely polygon intersections for 60 pairs, bisection births and exhaustive flag expansion for 224 simplices in four complexes | Supplied normals, 2D; these comparisons do not validate a normal estimator or a nerve lemma |
| Delaunay–Čech, and Čech persistence for points in dimension 1 to 3 | The full Čech complex of the same points: the same diagram below `maxSimplexDim`, value bits included, on 213 seeded runs and 54 exactly degenerate ones (lattices, repeated, collinear and coplanar points); GUDHI 3.12 `DelaunayCechComplex` (`exact` and `fast`) on 18 inputs: the same pairs per dimension, values within an **absolute** 1e-13 times the cloud's extent (8.4e-15 measured) | Radii, not squared; inputs whose ties double precision cannot represent agree to a few ulps (4 measured), not bit for bit; on lattices the triangulation may differ from CGAL's and keeps flat hull cells |
| Fixed-k cover | 12 fresh cases, n = 7 or 8, k = 1, 2 or 3, every simplex mapped to an independently computed rhomboidtiling cell and filtration | Unweighted 3D fixed-k slice; degeneracy and enumeration limits remain |
| Volume-optimal merge tree | HomCloud 5.4.0 LP results for four fixtures; exhaustive Z/2 filling-chain minimisation on 12 convex polygon triangulations; closure and invalid-input tests | The codimension-one merge tree [@obayashi-2018] on convex triangulations; not general-dimensional LP optimisation |

The ellipsoid reference accepts a SciPy iterate only when its finite primal upper bound and independent dual lower bound close to the stated tolerance; optimiser status alone is insufficient. Squared radii derived from the reported births are compared with a 6e-6 relative allowance, reflecting the implementation's numerical enclosure and floating-point slack.

Volume-optimal-cycle inputs reject missing faces, reversed face filtration, or simplices above the ambient dimension `dim + 1`; duplicate simplices use their earliest birth. Vertex indices alone cannot prove that a geometric embedding is convex: the caller must satisfy that precondition.
