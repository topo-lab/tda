# Numerical contracts and reference checks

These contracts describe the current source and built package. Passing a finite
corpus establishes agreement on those cases; it does not establish correctness
for every input. Experimental status remains attached to the named APIs.

## Persistence and pair identity

`getPersistentPairs` returns the actual birth/death simplices of the pairing
of the documented index filtration (value, dimension, colex; dimension 0 by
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
lower-star persistence use different constructions. Alpha uses squared radii;
Rips uses edge length; ellipsoid birth values use twice the intersection radius.
The zigzag engine uses F2; 2D cubical persistence (T and V) does not depend
on the field. General simplicial cohomology accepts its documented prime coefficient
field. Compare constructions, units, coefficient fields, top-dimensional and
essential bars explicitly when using another package.

## Diagram distances

Wasserstein is exact since 2026-10-05: `computeWassersteinDistance(a, b, q)` and
its dimension-filtered variant solve the transport problem with the diagonal as
one extra node on each side (L-infinity ground metric) by the network simplex
of the Rust core; Hera's auction and its `relativeError` option are gone. The
result is the rooted q-distance, not its q-th power. Tests compare it with the
independent exact SciPy assignment value at 1e-12 relative on 24 diagram pairs,
with GUDHI 3.12 + POT's exact solver on ot-wasm's fixture, and with a brute
force over partial matchings; the values Hera returned before were above the
exact ones by up to 3.7e-4 relatively at its default bound (measured on the
routing oracle, `test/engine_routing.test.mjs`). Above 2^24 transport arcs
(about 4,095 points a side) the call is refused. `q = Infinity` uses the
bottleneck path. Essential bars require the documented compatible dimensions
and counts. Pairs that are not persistence pairs (NaN, death below birth, a
birth of +Infinity, a death of -Infinity) are refused by every distance
method.

The explicitly named `*Greedy` methods are heuristic matching costs. They have
no optimality guarantee and must not be used as an exact Wasserstein metric.

## Experimental geometry and inverse persistence

| API family | Current independent evidence | Boundary of the claim |
|---|---|---|
| Zigzag, index and filtered variants | 24 Dionysus 2.2.3 sequences with 80 operations each, including actual removal and reinsertion; both entry points compare full intervals (the four entry points of the two former backends until 2026-10-05) | F2, valid face/coface operations (others are refused); this adds a deletion oracle to the older insert-only GUDHI fixture |
| Ellipsoid Čech | Independent NumPy PCA; SciPy constrained minimax primal points and independently fitted dual certificates on all 336 simplices in six 2D/3D complexes; 90 edges also compare to Ellphi 0.1.2 | Numerical radii, ambient dimension 2/3 and shipped size limits; the nerve differs from the ellipsoid flag construction |
| Ellipsoid flag | All 336 simplices in the same six complexes compare to exhaustive flag expansion of the fresh Ellphi pair births | Pairwise-intersection flag, not a nerve; PCA is compared by shape matrix because frame signs are nonunique |
| Wing flag complex | GEOS/Shapely polygon intersections for 60 pairs, bisection births and exhaustive flag expansion for 224 simplices in four complexes | Supplied normals, 2D; these comparisons do not validate a normal estimator or a nerve lemma |
| Delaunay–Čech, and Čech persistence for points in dimension 1-3 | The full Čech complex of the same points: the same diagram below `maxSimplexDimension`, value bits included, on 213 seeded runs and 54 exactly degenerate ones (lattices, repeated, collinear and coplanar points); GUDHI 3.12 `DelaunayCechComplex` (`exact` and `fast`) on 18 inputs: the same pairs per dimension, values within 1e-13 of the cloud's extent (8.4e-15 measured) | Radii, not squared; inputs whose ties double precision cannot represent agree to a few ulps (4 measured), not bit for bit; on lattices the triangulation may differ from CGAL's and keeps flat hull cells |
| Fixed-k cover | 12 fresh cases, n=7/8, k=1/2/3, every simplex mapped to an independently computed rhomboidtiling cell and filtration | Unweighted 3D fixed-k slice; existing degeneracy and enumeration limits remain |
| Volume-optimal merge tree | Fresh HomCloud 5.4.0 LP results for four fixtures; exhaustive F2 filling-chain minimization on 12 convex polygon triangulations; closure and invalid-input tests | Obayashi's codimension-one merge tree on convex triangulations; not general-dimensional LP optimization |

The ellipsoid reference accepts a SciPy iterate only when its finite primal
upper bound and independent dual lower bound close to the stated tolerance.
Optimizer status alone is insufficient: ten solves reported non-success but
had valid narrow certificates, and their count is printed. Squared radii
derived from the reported births are compared using a 6e-6 relative allowance, reflecting
the implementation's numerical enclosure and floating-point slack. Corrupted
higher-simplex births and an empty verification payload must fail.

Volume inputs now reject missing faces, reversed face filtration, or simplices
above the ambient dimension; duplicate simplices use their earliest birth.
Vertex indices alone cannot prove a geometric embedding is convex. The caller
must satisfy that precondition. Ambient dimension must be an integer.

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
GUDHI's, MIT; GUDHI 3.11.0's C++ headers are a native test oracle only).

References: [GUDHI SimplexTree](https://gudhi.inria.fr/python/latest/simplex_tree_ref.html),
[Dionysus API](https://www.mrzv.org/software/dionysus2/API.html),
[rhomboidtiling](https://github.com/geoo89/rhomboidtiling).
