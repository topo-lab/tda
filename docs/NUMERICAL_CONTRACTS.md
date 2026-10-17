# Numerical contracts and reference checks

These contracts describe the current source and built package. Passing a finite
corpus establishes agreement on those cases; it does not establish correctness
for every input. Experimental status remains attached to the named APIs.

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
raise). A consumer gets exact values whenever the geometry decides them: a
simplex whose minimal ball is a face's ball takes that face's value bit for
bit (`rust/tda-core/src/geometry/cech.rs`, the value rule).

## Alpha and k-fold filtration values

Since 2026-10-17 (report 33 of `research/rust-port-2026-10` in the TopoLab
workspace) every filtration value of the alpha complex (weighted or not, every
affine rank) and of the k-fold cover is:

- within 2^-44 relatively (at most 512 ulps) of the exact value the
  definition gives on the builder's simplices: the squared radius of the
  power sphere of the simplex's weighted vertices (`r2 + w0 = N / (4 den)`
  in the closed forms of `rust/tda-core/src/geometry/power_sphere.rs`), or
  the value a coface copies to a facet that is not Gabriel, the minimum over
  cofaces and the monotonicity repair applied to those exact values;
- the nearest double, rounded once, when that value is outside the normal
  range (subnormals and zero of either sign included), `+Infinity` or
  `-Infinity` beyond the double range;
- never NaN.

Simplices whose points have no common orthogonal sphere (affinely dependent
with inconsistent weights, as three collinear points of weight 0), and
those all of whose cofaces are such simplices, are not in the alpha complex
and are left out (the 2D path's triangulation has them where collinear
points lie on the border of the hull).

How. Each squared radius is computed in double from the closed forms with an
a-priori error bound (the absolute-value programs of Higham, *Accuracy and
Stability of Numerical Algorithms*, Lemma 3.3, plus an absolute term for
underflow); when the bound does not certify 2^-44, in double-double
(Joldes, Muller, Popescu, *ACM TOMS* 44 (2017), unit 2^-100); when that does
not either, in exact integer arithmetic with a correctly rounded quotient
(`rust/tda-core/src/geometry/exact_int.rs`). Every Gabriel test (the sign of
a power distance) is a double filter with a proved bound, decided exactly
when the filter cannot. Tiers 1 and 2 return a value only in [2^-1021,
2^1023), where the relative bound implies that the exact value is in the
normal range; the exact tier rounds the rest once. The k-fold radii are
computed from the input points (not the centred ones), scaled by a power of
two; a value that leaves [2^-1021, 2^1023) in the input's units is computed
again in those units, so it is not rounded a second time when scaled back.

What it covers. The contract is relative to the builder's triangulation. That
triangulation is regular for the lifted heights rounded to doubles; on
near-cospherical input it can differ from the exact Delaunay triangulation,
and the values are then those of the definition on the triangulation built.
It does not cover the Delaunay–Čech, Čech, Rips, witness, ellipsoid or other
builders' values.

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
2^-508, 15 alpha clouds from 2^-540 to 2^-512 and the k-fold cover at k = 1
on them, an edge at (1/2 + 2^-56) 2^-1074 (Codex's review), and no NaN on
400 clouds from 2^-1000 to 2^1000 with weights up to the largest doubles;
`kfold_exact_reference.rs` checks lattices at k = 1 and 2 scaled into the
subnormal range. `alpha_coplanar_gudhi.rs` compares three exactly coplanar
clouds with GUDHI's exact alpha complex.
`alpha_dcech_fixtures.rs`, `alpha_native_cpp.rs`, `alpha_native_gudhi.rs`,
`spheres_native.rs` and `geometry_witness_cpp.rs` check every recorded input
against the reference, and `kfold_exact_reference.rs` the k-fold values.
Measured worst errors against the correctly rounded exact value: 37 ulps
(5.3e-15) on 10,000 uniform points, 55 ulps (7.4e-15) on 100,000, 59 ulps
weighted, 0 on lattices and on the k-fold survey; the filtration order and
the persistence pairs equal those of the exact values on every corpus input.

## Persistence and pair identity

The module's `getPersistentPairs` binding (internal, not part of the public
API; the pair-identity tests call it) returns the actual birth/death
simplices of the pairing of the documented index filtration (value, dimension, lexicographic on the increasing vertex lists; dimension 0 by
the elder rule), computed by this package's reducer since 2026-10-05 (GUDHI's
cohomology reduction before). A death with infinite filtration has no death
simplex. Returned vertices are sorted. Pairing can depend on the simplex
ordering when filtrations tie; it does not identify a unique representative
cycle. The test corpus compares dimensions and lifetimes against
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
intersection radius itself (`'radius'`; twice it until 0.3.0).
The zigzag engine uses F2; 2D cubical persistence (T and V) does not depend
on the field. Every function that takes `coeff` accepts any prime from 2 to
2^31 − 1. Compare constructions, units, coefficient fields, top-dimensional and
essential bars explicitly when using another package.

## Diagram distances

`diagramWasserstein(D, E, { order, internalP })` and `diagramBottleneck(D, E)`
each take the pairs of one homology dimension (`D.pairs[k]`, `[birth, death,
…]`) and return the distance and an optimal matching. Since 0.3.0 they run
ot-wasm's ot-core code, copied verbatim into `rust/ot-diagram`
(`UPSTREAM.json` records the ot-wasm commit and each file's SHA-256;
`node scripts/sync-ot-diagram.mjs --check`, run by `npm test`, fails on any
difference), so they return what the functions of the same names in
`@topolab/ot-wasm` return, with ot-core's checks and messages.

Wasserstein is exact since 2026-10-05: the transport problem with the
diagonal as one extra node on each side, solved by ot-core's network simplex;
Hera's auction and its `relativeError` option were removed on 2026-10-05. The
ground metric is `L_internalP`, default `Infinity` (the L-infinity metric of
earlier releases). `order` is required, finite and at least 1; `order:
Infinity` is refused (the bottleneck distance is `diagramBottleneck`). The
result is the rooted q-distance, not its q-th power. Tests compare it with the
independent exact SciPy assignment value at 1e-12 relative on 24 diagram
pairs, and (`rust/ot-diagram/tests`) with GUDHI 3.12 + POT's exact solver on
ot-wasm's fixture and with a brute force over partial matchings; the values
Hera returned before were above the exact ones by up to 3.7e-4 relatively at
its default bound (measured on the routing oracle,
`test/engine_routing.test.mjs`). Against the port the package ran from
2026-10-05 until 0.3.0, Wasserstein values can differ in the last bits; the
bottleneck values are the same bit for bit. There is no size limit: the solver
builds the dense (n + 1) x (m + 1) cost matrix, so a very large problem is
attempted and may exhaust the module's memory (until 0.3.0 a problem above
2^24 transport arcs was refused). Essential points are matched among their own
kind (death `Infinity`; birth `-Infinity`; both); differing counts give
`Infinity`. Pairs that are not persistence pairs (NaN, death below birth, a
birth of +Infinity, a death of -Infinity) are refused with a `RangeError` by
both functions.

The greedy approximations (`computeWassersteinDistanceGreedy` and its
per-dimension form), the cost of a greedy matching rather than a distance,
were removed in 0.3.0.

## Experimental geometry and inverse persistence

| API family | Current independent evidence | Boundary of the claim |
|---|---|---|
| Zigzag, on operation indices and on values | 24 Dionysus 2.2.3 sequences with 80 operations each, including actual removal and reinsertion; both forms of `zigzagPersistence`'s result (`indexPairs`, and `pairs` when every operation has a value) compare full intervals (the four entry points of the two former backends until 2026-10-05) | F2, valid face/coface operations (others are refused); this adds a deletion oracle to the older insert-only GUDHI fixture |
| Ellipsoid Čech | Independent NumPy PCA; SciPy constrained minimax primal points and independently fitted dual certificates on all 336 simplices in six 2D/3D complexes; 90 edges also compare to Ellphi 0.1.2 | Numerical radii, ambient dimension 2/3 and shipped size limits; the nerve differs from the ellipsoid flag construction |
| Ellipsoid flag | All 336 simplices in the same six complexes compare to exhaustive flag expansion of the fresh Ellphi pair births | Pairwise-intersection flag, not a nerve; PCA is compared by shape matrix because frame signs are nonunique |
| Wing flag complex | GEOS/Shapely polygon intersections for 60 pairs, bisection births and exhaustive flag expansion for 224 simplices in four complexes | Supplied normals, 2D; these comparisons do not validate a normal estimator or a nerve lemma |
| Delaunay–Čech, and Čech persistence for points in dimension 1-3 | The full Čech complex of the same points: the same diagram below `maxSimplexDim`, value bits included, on 213 seeded runs and 54 exactly degenerate ones (lattices, repeated, collinear and coplanar points); GUDHI 3.12 `DelaunayCechComplex` (`exact` and `fast`) on 18 inputs: the same pairs per dimension, values within 1e-13 of the cloud's extent (8.4e-15 measured) | Radii, not squared; inputs whose ties double precision cannot represent agree to a few ulps (4 measured), not bit for bit; on lattices the triangulation may differ from CGAL's and keeps flat hull cells |
| Fixed-k cover | 12 fresh cases, n=7/8, k=1/2/3, every simplex mapped to an independently computed rhomboidtiling cell and filtration | Unweighted 3D fixed-k slice; existing degeneracy and enumeration limits remain |
| Volume-optimal merge tree | Fresh HomCloud 5.4.0 LP results for four fixtures; exhaustive F2 filling-chain minimization on 12 convex polygon triangulations; closure and invalid-input tests | Obayashi's codimension-one merge tree on convex triangulations; not general-dimensional LP optimization |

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
that run's built WASM. Local checks have passed; a remote run must be verified
separately. The Python reference is GUDHI 3.12.0; the module compiles no GUDHI
header since 2026-10-05 (its farthest-point sampling is an edited port of
GUDHI's, MIT; GUDHI's C++ headers were a native test oracle until 2026-10-16, and their diagrams are recorded fixtures since: `rust/tda-core/tests/persistence_gudhi.rs`, `alpha_native_gudhi.rs`).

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
