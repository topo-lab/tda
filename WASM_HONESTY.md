# Honesty: what this package is vs. what it is not

This document is the source of truth for claims in README, package.json, types, tests, and CI.
A previous pass confirmed these facts but failed to write them. This file records them.

## Changed in this tree vs. waiting on founder publish

### Changed here (docs / tests / goldens)

- Docs no longer treat `npm install tda-wasm` as a working install path.
- The only GitHub release is **v0.1.0**, asset **`tda-wasm-dist.tar.gz`** (not `tda-wasm-release.tar.gz`). There is **no v0.1.1**.
- Default Wasserstein methods use the selectively vendored Hera
  optimal-transport implementation. The former one-sided greedy approximation
  remains only under explicitly named `*Greedy` methods.
- The default Rips path is GUDHI 3.11.0 `Rips_complex`; the prior
  Boost/Emscripten compile-blocker claim did not reproduce with em++ 4.0.15.
  The old manual simplex-tree expansion remains available only through
  explicitly named `*Manual` fallback methods.
- Alpha golden is weighted 3D (dim 3, 29 simplices), not 4D unweighted 31 simplices.
- CI GUDHI 3.11.0 headers vs Python gudhi 3.12.0 ground_truth.json. Not claimed to match.
- Node 20 only in CI.

### Still waiting on founder publish (do not claim these exist)

- Public package registry: unpublished. Do not advertise `npm install tda-wasm` as working.
- Public repo: the GitHub repository is private.
- Real v0.1.1: there is no v0.1.1 GitHub release. Do not invent one.
- Issue #6 and other founder-owned follow-ups remain founder-side until they land.

## Implementation facts (do not inflate)

| Area | Fact |
| --- | --- |
| Wasserstein | Default methods call Hera's auction-based optimal-transport implementation (default relative-error tolerance 0.01; internal ground metric L-infinity). Explicit `*Greedy` methods retain the former one-sided approximation and must not be described as OT. The legacy fixture remains q=1 -> 0.3 and q=2 -> sqrt(0.03) under both algorithms because that matching was already optimal. A differential fixture proves the backend distinction: Hera 4 vs greedy 6 for q=1, and Hera sqrt(10) vs greedy sqrt(26) for q=2. |
| Bottleneck | Golden 0.1 on the same pair used in tests. |
| Rips | Default point-cloud and distance-matrix methods instantiate GUDHI 3.11.0 `Gudhi::rips_complex::Rips_complex<double>`. Explicit `*Manual` methods retain the former simplex-tree expansion as a differential-tested fallback. Experimental status is unchanged. |
| Alpha | Weighted 3D Alpha complex: dim 3, 29 simplices after the golden fix. |
| Geometry provenance | Alpha, Čech, bottleneck, subsampling, witness, the Rips-type ellipsoid complex, the 2D wing complex and the k-fold cover complex are original code in `src/geom/` plus the vendored Geogram Delaunay PSM, not GUDHI calls. Alpha, Čech, bottleneck, subsampling and witness reproduce the former CGAL-backed binary's output on the recorded fixtures; that binary, not Python gudhi, is the oracle for those. The ellipsoid complex has no CGAL-backed predecessor and is oracled differently — see its own rows. The wing complex is derived from Weng–Zhao 2026 (no reference implementation exists); its oracle is the independent native harness in `test/native/test_wing.cpp`. The k-fold cover complex is oracled against the `geoo89/rhomboidtiling` reference — see its own rows. |
| Ellipsoid complex | **A flag complex (Rips-type), not a nerve.** This is not a hedge: the source paper (arXiv:2408.11450, Canova-Kališnik-Moser-Rieck-Žegarac) states it in Def. 2.2 — "the Rips-type ellipsoid complex is a *flag complex*" — and its §2.1 explicitly considers the Čech-like nerve variant and rejects it as too expensive. A simplex enters when all its vertices' ellipsoids intersect **pairwise**, which is strictly weaker than sharing a common point, so no nerve lemma applies. Implemented in `src/geom/ellipsoid_complex.hpp`; only the flag expansion is GUDHI's (`Simplex_tree::expansion()`, the same call the Rips builder makes). Ambient dimension 2 and 3 only; 4+ throws. Filtration values are **twice** the birth radius (the Rips-comparable scale), which is also what the reference implementation emits, and `maxFiltration` is in those same units. |
| Ellipsoid solver | The birth radius is **not** computed by the paper's nested outer-bisection-on-r with an inner minimization, and the difference is provable rather than a judgement call: the Gilitschenski-Hanebeck function of Prop. 3.1 factors as `K(s; r) = 1 - g(s)/r^2`, so the entire r dependence is a scalar and `max_s g(s)` gives r\* in closed form. We solve one 1-D concave maximization as a bracketed root-find on the analytic derivative. Consequences worth stating: accuracy is bounded by double-precision rounding rather than by the reference's 1e-3 bisection tolerance, and the `solver_tolerance` parameter is a *certified* relative error on r\*, derived from a two-sided enclosure (secant below, tangent above) that concavity supplies for free — not a bracket width that happens to correlate with error. The K-function and the reference's nested bisection are also implemented (`EllipsoidPencil`, `ellipsoid_pair_birth_gh12`), in a different basis, as an independent second opinion; they are not the shipped path. The shipped solver is differentially checked against both, with stated tolerances rather than an unqualified "verified": the certified enclosure must contain the GH12 nested-bisection answer to within that bisection's own 1e-3 radius tolerance (pinned in `test/native/test_ellipsoid.cpp`), and the ellphi oracle agrees with the shipped births to 1.4e-13 relative over the 2232 fixture edges (see the oracles row). |
| Ellipsoid oracles | Deliberately **not** bit-exact fixtures, unlike every other `src/geom/` path. There is no CGAL-backed predecessor to record, and pinning an iterative solver bit for bit across compilers is not achievable and would not mean anything if it were. Three layers instead, and the policy is written out in `test/native/gen_ellipsoid_fixture.py`: (1) the **primary gate** is a verifier — for every fixture edge with claimed birth r\*, an independent high-iteration K-function evaluation must satisfy `min_s K(s; r*-d) < 0 <= min_s K(s; r*+d)`; this pins no iterative internals and is stable across compilers, 2232/2232 confirmed; (2) **t-uda/ellphi 0.1.2 (MIT)**, an independent solver for the same quantity, agrees to 1.4e-13 relative over the same 2232 edges; (3) **a-zeg/ellipsoids**, the paper's own reference, agrees to within its own 1e-3 radius tolerance (worst observed 1.968e-3 on the filtration value, band 2.0e-3). Fitted shape matrices *are* pinned tightly against the reference (1e-11), because fitting is plain arithmetic and is where a convention mismatch would hide. |
| Ellipsoid reference code | Neither external implementation is vendored, redistributed or transcribed. `a-zeg/ellipsoids` carries **no licence at all** and is only ever *run* out of tree to record numbers. `t-uda/ellphi` is MIT and was evaluated for vendoring; the decision was not to vendor (see THIRD_PARTY_LICENSES.md). Nothing from either ships in the `.wasm`. |
| q = 1 equals Rips | Measured, not asserted: at `axesMode = 1` every ellipsoid is exactly the unit ball and the emitted filtration is **bit-identical** to the repo's Rips edge length. Checked in both directions — natively against a verbatim copy of `euclidean_distance` (1560 edges, 2D and 3D, zero mismatches, plus a degenerate coincident-neighbourhood case in PCA-axes mode checked the same way) and through WASM against the real GUDHI `Rips_complex` path (306 edges in 2D and 3D, same simplex count, `===` on every filtration value). This works because the isotropic case is short-circuited to an exact identity shape matrix and the solver's warm start is the exact maximizer there, so no iteration runs. |
| k-fold cover | The order-k Delaunay mosaic filtered by the squared radius function is the **exact (order-k Delaunay nerve)** of the k-fold cover: sublevel sets are homotopy equivalent to `Cover_k(X, r)` at every radius and the equivalence commutes with inclusions (Edelsbrunner–Osang, *The Multi-cover Persistence of Euclidean Balls*, SoCG 2018, LIPIcs 99:34, "Almost Nerve" lemma; journal version DCG 65 (2021) 1296–1313). Persistence of the filtration therefore EQUALS multicover persistence — this is the one construction here that needs no approximation tag. What is exact is the *homotopy type*: the filtration VALUES are still double precision, like every other value in `src/geom/` (see Precision below). Implemented from the papers (EO arXiv:2011.03617 Algorithm 1, Lemmas 2/3 and Theorem 5 for the combinatorics; Section 6 Lemma 6/7 for the radii). 3D and unweighted only; the level-by-level vertex discovery relies on Theorem 5, which does NOT hold for weighted points, so weighted input throws. |
| k-fold cover oracle | `test/native/kfold_fixture.txt`, generated by `test/native/gen_kfold_fixture.py` from the CGAL-backed reference implementation `geoo89/rhomboidtiling`. That reference is MIT but CGAL-bound: it is used as a fixture GENERATOR only — never vendored, never linked, never transcribed. Its output data carries no licence obligation. Mosaic cell counts match the oracle exactly on every fixture case, including 346,203 (FCC) and 352,705 (HCP) cells at n = 512, k = 4. Radii agree to ≤ 3e-13 relative on uniform-random clouds and ≤ 9e-9 on jittered close packings. The k = 1 output is additionally checked against `weighted_alpha_complex_3d` (the order-1 mosaic with R_1 IS the alpha filtration), and the level-by-level build against an independent exhaustive brute force over all quadruples with exact in-sphere signs at n ≤ 25. |
| k-fold cover degeneracy | This family's flagship inputs are lattices, which are degenerate by construction. Policy: triangulation combinatorics stay exact (Geogram predicates); the interval-structure side tests are SIGNS and are decided exactly (a degree-6 circumcentre-side polynomial with a Geogram `expansion_nt` fallback whenever the double evaluation lands inside a relative guard, counted in `diagnostics.exactSignFallbacks`); radius VALUES are doubles, and squared radii above `4 * (bounding-box diagonal)^2` are replaced by `+Infinity`. `diagnostics.clampedCells` counts the mosaic CELLS that come out non-finite (over all radii), not the circumspheres over the bound — equal-radius rhomboids come in intervals, so one over-the-bound circumsphere hands `+Infinity` to a whole interval, and the two numbers differ by roughly the interval size (n = 40 at k = 1: 6 circumspheres, 22 cells). Near-degenerate quadruples on lattice-like input have mathematically genuine but astronomically large circumspheres (radius ~ 1/sagitta, reaching 1e12 and beyond) whose double value carries no usable digits; beyond `r = 2·diam(X)` the k-fold cover is already a single contractible blob, so no feature can be born or die there. Do not describe clamped cells as "dropped for speed": they are dropped because their values are not computable in double. |
| k-fold cover: what it refuses | Coincident points throw by index. So does exactly cospherical input that makes two order-j sites coincide, with the offending subset in the message: an exact rectangle does that at j = 2, an integer grid and an unjittered close packing do it from k = 2 on (measured: 23 of 235 order-2 sites redundant on an unjittered 48-sphere FCC packing, 304 of 604 on a 5³ integer grid). Before this round those cases were accepted and silently returned a mosaic with vertices missing, which is why the FCC/HCP fixtures were jittered on the oracle's advice rather than by requirement. An integer grid at k = 1 is fine and is tested. Do not claim the k-fold cover works on exact lattices for k >= 2 — it refuses them. |
| k-fold cover: exact-sign coverage | The `expansion_nt` fallback does **not** fire on any fixture case, jittered FCC/HCP at n = 512 included (measured: 0 fallbacks everywhere). Coverage comes from a constructed tie — a north pole plus three points on the equator of the unit sphere, so the tetrahedron's circumcentre lies exactly on the plane of one face — which does reach it and is checked against the alpha complex at k = 1 and the brute-force builder at k = 2 and 3. On that tie the choice of convention is a free one: recompiling both side tests strictly (`> 0` rather than `>= 0`) leaves the whole stream bit-identical, because a tie forces the circumsphere of `A_on \ {a}` to coincide with the circumsphere of `A_on` and both readings satisfy EO'20 Lemma 7. |
| k-fold cover: rejected shortcut | Enumerating candidate 4-rhomboids from the ORDER-1 Delaunay neighbour graph is exact at k = 1 and badly incomplete from k = 2 on. Measured coverage of the true 4-rhomboid set on uniform random clouds (n = 40 and 80, mean Delaunay degree 11-12): 100% at k = 1, 35% at k = 2, 16% at k = 3, 9% at k = 4. A quadruple whose circumsphere holds m > 0 points is Delaunay for X minus those m points, not for X, so nothing makes its four points pairwise Del_1-adjacent. `test/native/test_kfold.cpp` pins this so the shortcut cannot be reintroduced as an "optimisation". |
| k-fold cover demo | The FCC-vs-HCP discrimination of Osang–Edelsbrunner–Saadatfar (*Soft Matter* 17 (2021) 9107–9115) reproduces through this builder on jittered n = 512 close packings, k = 4, in squared-radius coordinates and per sphere: feature A = (0.375, 0.667) is 0.000 in FCC and 0.574 in HCP; feature B = (0.375, 0.750) is 1.338 in FCC and 0.764 in HCP, a ratio of 1.75 : 1. The absolute densities are diluted against the paper's interior-only statistics by boundary effects at n = 512; only the discriminating signature is claimed. |
| Licensing | No CGAL header is included or compiled. Verify with `grep -ri cgal src/` (comments only) and by checking the built `.wasm` for CGAL symbols. |
| Witness | Euclidean *weak* witness complex only. No strong/exact witness complex. Implemented in `src/geom/witness_complex.hpp`, a transcription of GUDHI 3.11.0's `Witness_complex` enumeration (not a call into GUDHI's witness headers, which reach CGAL through `Euclidean_witness_complex`). Landmarks via deterministic farthest-point sampling, fixed starting index 0, not random. Pinned to `test/native/witness_fixture.hpp` — 20 cases, 457 simplices recorded from the former CGAL-backed binary — and differential-tested against that binary over 495 configurations. Python gudhi was still not run for this. |
| Wing | 2D **flag complex (Rips-type)** of pairwise (q,θ)-wing intersection (Weng–Zhao, AIMS Mathematics 11(1):785–809, 2026, doi:10.3934/math.2026034). **Never a nerve.** First public implementation; 3D is open research and is not attempted. Pair births are analytic (homothety 2×2 solves), not iterative re-intersection. Two normal modes: caller-supplied, or osculating-circle fit on kNN with PCA fallback. Estimated-normal failure modes (inflection, flips, two-scale coupling) are documented in the header. |
| Zigzag JSON | Insert-only SimplexTree subset, not a full zigzag filtration engine. |
| CI | GUDHI 3.11.0 headers, Node 20 only. |
| Ground truth | test/ground_truth.json recorded with Python gudhi 3.12.0. Do not claim CI headers match that Python package. |
| Precision | Triangulation combinatorics are exact — Geogram's own robust predicates decide them. Filtration VALUES are double precision, and degeneracy is judged by relative tolerance, not by an exact kernel. Values carry last-bit rounding. This is the same class of caveat the old `CGAL::Epick_d` build had; it is not a regression from it, and it is not exactness. |
| Emission order | The order of simplices among equal filtration values is not part of the API and is not guaranteed stable across versions or builds. Results are sets of (vertices, filtration) records. Do not pin tests or downstream code to array positions. |
| Reproducibility | For input in general position, repeated calls give identical output — same set, same order, same values (measured: 40/40 random double-precision clouds, 20-220 points). For exactly cospherical input (integer lattices in particular) the simplex SET itself is not reproducible: several regular triangulations are valid and Geogram picks among them with a randomized insertion order seeded from `std::random_device` plus a process-global RNG that advances between calls (measured: 40/40 integer-grid clouds differed between two calls in the same process). Different valid triangulations of the same cospherical points give homotopy-equivalent alpha complexes, so the persistence diagram is not expected to move — but that is reasoning, not a measurement here. This behavior predates the v0.2.0 CGAL removal work and is unchanged by it. **Exception, k-fold cover only:** that path supplies its own Morton insertion order, disables Geogram's reorder and resets Geogram's RNG, so it is reproducible bit for bit on cospherical input too (pinned natively and through WASM). Lattices are its flagship input, so a fluctuating mosaic there would be a defect, not a caveat. The weighted-alpha path is deliberately left on Geogram's order: its recorded fixtures were taken with it, and changing it is a separate piece of work with its own re-pinning. |

## What not to claim

- Not all of GUDHI.
- Not published to the public package registry.
- Not a public GitHub repo until the founder makes it so.
- Not v0.1.1.
- Not that the explicitly named Wasserstein `*Greedy` methods are optimal
  transport; only the default methods use Hera.
- Not that CI GUDHI 3.11.0 equals the Python 3.12.0 ground-truth generator.
- Not strong/exact witness complex: only the Euclidean *weak* witness complex is implemented.
- Not random landmark sampling: witness complex landmarks use deterministic farthest-point sampling.
- Not that the wing complex is a nerve: it is the flag complex (Rips-type) of pairwise wing intersection. 2D only.
- Not that estimated wing normals match the paper's exact-sampling second-derivative normals: the paper never specifies an estimator; inflection, flips and two-scale coupling are documented failure modes.
- Not that `src/geom/` results are validated against Python gudhi: the oracle is
  the previous CGAL-backed WASM build, recorded as fixtures in `test/native/`.
  The wing complex is an exception: there is no former-CGAL oracle; native tests
  pin a closed form, an independent polygon-pair bisection, and theorem sign cases.
- Not that double-precision geometry is exact: near-degenerate input carries the
  same numerical caveats the old `CGAL::Epick_d` build had. Only the
  triangulation combinatorics are exact; filtration values are not. The k-fold
  cover's "exact (order-k Delaunay nerve)" label is about the HOMOTOPY TYPE of
  the model, not about the arithmetic — do not let the two be conflated.
- Not that the k-fold cover supports weighted points, higher dimensions, the
  full (r, k) multicover bifiltration, or half-integer (slab) slices. Only the
  fixed-k slice in 3D on unweighted points is implemented.
- Not that `geoo89/rhomboidtiling` is vendored or ported. It is an oracle
  generator for fixture data and nothing else; `src/geom/kfold_cover.hpp` was
  written from the published papers.
- Not that simplex emission order is stable: it is not guaranteed across
  versions or builds, and consumers must not depend on it.
- Not that output is bit-reproducible on exactly degenerate (cospherical)
  input: it is not, and the simplex set itself can change between two calls.
  Reproducibility is claimed only for input in general position. The k-fold
  cover is the one exception, because it supplies its own insertion order; do
  not generalize that to the other builders.
- Not that the k-fold cover accepts exact lattices for k >= 2, or coincident
  points at any k: it throws on both, with the offending indices or subset named.
- Not that the k-fold cover's exact-arithmetic fallback is exercised by the
  lattice fixtures. It is not — zero fallbacks on every fixture case. Only the
  constructed tie cloud reaches it.
- Not that the ellipsoid complex is a nerve, an ellipsoidal Čech complex, or
  covered by a nerve lemma. It is a flag complex built from *pairwise*
  intersections, which is what the paper builds. The true ellipsoidal Čech
  complex (per-simplex minimal common-intersection radius) is a different
  construction and is **not implemented here**.
- Not that the ellipsoid complex is validated against Python gudhi or against a
  CGAL-backed predecessor: neither exists for it. The oracles are an independent
  sign-change verifier plus two external implementations run out of tree.
- Not that ellipsoid birth radii are pinned bit for bit like the other
  `src/geom/` fixtures. They are pinned to stated tolerances against stated
  oracles, and the deviation is deliberate and documented.
- Not that any part of `a-zeg/ellipsoids` or `t-uda/ellphi` is vendored,
  redistributed, or transcribed into this repo.
- Not that the ellipsoid complex works above ambient dimension 3: it throws.
- Not that the ellipsoid complex is cheap without a `maxFiltration`. Every pair
  of ellipsoids eventually touches, so an uncapped run has a complete proximity
  graph and flag expansion enumerates all C(n,3) triples.

When in doubt, this file wins over marketing copy in README.
