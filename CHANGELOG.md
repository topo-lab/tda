# Changelog

All notable changes and fixes to this project are documented in this file.

## [Unreleased]

- Use a bounded dense edge-position table during facet preparation: at most
  65,536 u32 slots (256 KiB) and four slots per edge. Larger or sparse blocks
  retain binary search; emit edge boundaries directly from their vertex ordinals.
  Preserve simplex ordering, values and closure errors;
  see `docs/PERFORMANCE-INVESTIGATION-20261013.md` for scope and evidence.
  Rust 1.98.1 / wasm-bindgen 0.2.128 / binaryen 132: `dist/tda.wasm`
  is 1,574,657 bytes (gzip -9: 579,294 bytes).

- Report checked wasm32 vector Layout overflows as `TOO_LARGE`, with wide requested
  bytes, phase, input metadata and the single-allocation ceiling. Preserve native
  allocation expressions and all numerical fixtures.
- Accept packed zigzag records without expanding per-operation JavaScript objects;
  verify the report-50 weighted-alpha and zigzag stops in Node, Chrome and WebKit.
- Refuse object-form zigzag input before its extra packed JavaScript copy exceeds
  the conservative 1 GiB conversion budget; return `TOO_LARGE` with a lower-bound
  byte request and leave the loaded instance usable.

- Raise the main and ladder WebAssembly declared maximum to 4 GiB (2026-10-19).
  Hosts may refuse growth earlier. Recorded below-maximum growth refusals report
  reached memory as `details.limitBytes`, retain the module maximum in
  `details.declaredMaxBytes`, and use reached memory for fit estimates. The
  message names both limits; the next small call remains usable. Native code
  and numerical fixtures are unchanged. Report 50 supersedes the 2 GiB policy
  recorded in the 2026-10-18 investigation below.

- Name large allocation stages, format memory sizes in MiB/GiB, and offer
  rounded-down fresh-instance fit estimates with growth methods and labelled
  report-42 references. Exercise each estimate at 64 MiB; retain exact bytes
  and unknown live usage in the typed error details.

### Historical investigation (superseded 2026-10-19): retain the 2 GiB memory maximum after the 4 GiB browser check (2026-10-18)

An experimental 4 GiB build succeeds in Node 24, installed Chrome/Edge,
Playwright Firefox/WebKit and macOS Safari 26.6.2. Safari on the iOS 27.1
Simulator refuses growth of the actual module to 4 GiB, so the main and ladder
defaults stay at 2 GiB. The cap originated in Emscripten's default and was
preserved by the wasm-bindgen switch. README and WASM_HONESTY state that history
and the measured compatibility boundary.

Opt-in Node and direct browser tests exercise the Report-42 alpha workload at
1,048,576 points, every generated array view/input copy at unsigned high
addresses, and real 4 GiB allocator exhaustion with correct limit metadata and
next-call recovery. Run them against the experimental build with
`TDA_TEST_4GIB=1` or the browser runners' `--memory-4gib --targets direct`.
Ordinary tests keep their existing small workloads; the experimental data-URL
import is left to runtime so webpack can still build the ordinary test app.
No numerical fixture, production memory default or algorithm changes.

- Record wasm allocator failure without allocating diagnostics; recover every engine call by replacing the instance from the compiled module. Throw typed `TOO_LARGE` details; invalidate old handles and keep the next call usable. Empty-record traps remain internal errors. Restore native algorithms and document OS/native abort behavior.


### Added: Edge and on-demand Safari browser checks (2026-10-17)

The default packed-package browser test includes installed Microsoft Edge
(optional, like Playwright WebKit and Firefox). `npm run test:browser:apple`
opens real Safari and iOS 27.1 Simulator Safari. Each of the same six pages
POSTs its encoded results for exact comparison with Node; no WebDriver is
required. The GUI command stays outside ci-local and cleans up its simulator.
The harness tests cover POST encoding, timeout/late results, missing-browser
SKIP policy, and detection of a deliberate one-ulp difference.

- Expand the GUDHI data-only harvest to 3,059 public API cases (2,048 new), with 222 pinned known differences and independently checked bottleneck/duplicate-label analyses. Store lossless gzip case arrays with deduplicated inputs; retain SHA-256 provenance for external original observations. Source coverage remains partial; engine code is unchanged.

- Correct the 4D CubicalRipser harvest adapter to compare H3 instead of masking it. Both zigzag and cubical engines already return the exact bar; add independent F2 regressions for higher-dimensional classes and reject fixture selections that hide expected bars. No engine behavior changes.

- Extend the nine-library upstream harvest with complete PHAT torus data, cellular and discrete cubical zigzags, diagram distances, tutorials and numerical snapshots. Preserve earlier records, add exact disagreement certificates, and leave engine code unchanged.

- Certify k-fold interval side signs with the cancellation-aware bound at every radius, including small almost-collinear clusters. Count cells whose radii overflow on emission in `diagnostics.clampedCells`, including cells removed by a cutoff.

- Fix k-fold cover complex and persistence replacing large finite squared radii with Infinity. Retain certified radii above the historical bounding-box threshold; the non-convex upstream cluster now agrees with exact rational values at orders 2 and 3. Strengthen large-radius interval side-sign filtering against cancellation in almost-flat supports.

### Added: expanded upstream TDA numerical fixtures (2026-10-17)

Expand all nine upstream-library manifests with per-case provenance, installed
oracle outputs, source inventories and explicit exclusions. Replay Ripser,
CubicalRipser 2D/3D, PHAT, Dionysus zigzag, Hera distances, persim, HomCloud,
giotto-tda and exact-CGAL rhomboid data through public APIs. Pin seven known
difference records, including finite k-fold radii independently certified with
rational arithmetic. Geometry checks retain the 2^-44 relative contract.
Research scripts and environments live outside the product repository. Engine
code is unchanged; source-by-source conversion remains explicitly partial.

### Added: GUDHI release fixture harvest (2026-10-17)

Data-only GUDHI 3.13.0 fixtures exercise 1,011 public API cases across
complexes, persistence, zigzag, distances and representations, including
45 cases retaining numerical C++ assertions. The manifest records 37
out-of-scope inputs, six known differences, and a disposition for each of
585 source files. Exact rational analyses certify four bottleneck rounding
differences. Harvest infrastructure lives outside the package repository;
tests use only package fixtures and the public API. Engine code is unchanged.
Coverage remains partial, with unconverted sources and assertions explicit.

### Fixed: exact k-fold centring and level sites (2026-10-17)

Fixes #77. The builder translates only when coordinate differences preserve
every input bit, and decides each level's geometry on exact subset sums and
lifted heights. Near-degenerate inputs no longer silently acquire the mosaic
of rounded coordinates. The 2^-44 filtration-value contract is unchanged.
Re-recorded native and WASM fixtures keep their old outcomes under `before`;
exact-reference, exact-enumeration and rhomboidtiling checks accompany them.
### Added: upstream test harvest across 9 TDA libraries (2026-10-17)

Harvested independent golden test cases, sample datasets, and benchmarks from
9 upstream TDA packages (Ripser, CubicalRipser, PHAT, Dionysus 2, Hera, persim,
rhomboidtiling, HomCloud, giotto-tda) under `test/fixtures/upstream/<package>/`
with corresponding test suites in `test/upstream_<package>.test.mjs`. All tests
verify agreement with `tda-wasm` public APIs (exact where mathematical
definitions permit, or within declared numerical tolerance). One mathematical
disagreement in `persim` duplicate bar persistence landscapes was identified,
proven, and documented in `test/fixtures/upstream/persim/DISAGREEMENTS.md`.

### Fixed: exact collinear alpha hull at extreme scales (2026-10-17)

Rank-one weighted alpha hull predicates use exact integers outside the safe
expansion range. This prevents debug panics and release simplex loss at
large, tiny, or mixed coordinate scales; filtration values retain the
power-sphere one-rounding fallback. Unit-scale expansion operations are unchanged.

### Changed: combined exact triangulation and smallest-ball build (2026-10-17)

The exact lifted-height, affine-rank and opt-in `flatTolerance` changes now
include the Čech accuracy changes. The combined `dist/tda.wasm` is 1,489,455
bytes; the installation size estimate is about 1.5 MB. Re-recorded fixtures
keep the accuracy branch's entries under `before` or `# before`, with both
exact triangulation and exact radius checks retained.

### Added: `flatTolerance`, opt-in flattening of nearly flat clouds (2026-10-17)

`alphaComplex`, `alphaPersistence` and `delaunayCechComplex` take
`flatTolerance` (a finite number `>= 0`; default off, the exact rank below).
A cloud of full exact affine rank whose least-squares line (tried first) or
plane moves no point farther than `flatTolerance` times its extent (the
largest distance from the centroid) is projected onto it, and the result is
the exact complex of the projected points (computed in double), with
`flattened: { rank, maxDistance }` on the complex and on the persistence
result. Exactly flat input is never changed. For unweighted input every
radius-scale diagram is within bottleneck distance `maxDistance` of the
input's; for weighted input no bound is claimed. `flatTolerance: 1e-11`
reproduces the flattening decisions of the tolerance that was always on
before 2026-10-17, not its values. The raw `weightedAlphaComplexFlat`,
`weightedAlphaPipeline` and `delaunayCechComplexFlat` take the tolerance as a
last argument (NaN or omitted: off) and return `flattenedRank` and
`flattenedMaxDistance` when they flatten. `dist/tda.wasm` is about 1.4 MB
(1,367,050 bytes).

### Changed: the regular triangulations are exact; alpha is GUDHI's exact alpha complex (2026-10-17)

The regular triangulations under the weighted alpha, Delaunay–Čech and
k-fold builders are now the regular (weighted Delaunay) triangulations of
their input in exact arithmetic. Their predicates read Geogram's lifted
rows until now: the coordinates centred on a rounded centroid,
`t = sqrt(W - w)` and the heights `((t^2 + x^2) + y^2) + z^2`, each rounded
to a double, so the triangulation was regular for slightly different sites,
and the alpha values were exact only for that triangulation (report 33,
open risk 1). Now every sign is exact on the caller's coordinates and
weights with the heights `|p|^2 - w`: a filter in doubles with a proved
bound, an orthocentre stage for near-cospherical sites, then expansion
arithmetic, or integers where expansions could underflow
(`rust/tda-core/src/triangulation/predicates.rs`). Below full rank the
affine rank is exact (no tolerance) and coplanar or collinear clouds are
triangulated in their own coordinates with their heights in space (no
rounded projection; `rust/tda-core/src/alpha/frame.rs`). The weighted
alpha path breaks ties by CGAL's rule (decreasing lexicographic order,
heights raised), the rule under GUDHI's `AlphaComplex`.

Evidence (report 34): on 27 degenerate and near-degenerate clouds (lattice
subsets, FCC, integer and rounded spheres, sheets 1e-6 to 1e-13 thick,
tilted and flat grids, a weighted line, decimal planes) the complex is
GUDHI 3.12.0's exact alpha complex simplex for simplex, the values within
2^-43 and the Z/2 pairs matched (`rust/tda-core/tests/alpha_exact_gudhi.rs`);
every triangulation of the test corpora is regular in exact rational
arithmetic (`exact_reference::check_regular_in`), and the monotonicity
repair raises no exact value on any of the 1,700 recorded alpha inputs
(179 before).

Behaviour changes (rows in `docs/MIGRATION-0.3.md`, "Results that changed
after 0.3.0"):
- On input in general position nothing changes: the recorded uniform,
  weighted, offset and scaled corpora give the same simplices, values and
  orders bit for bit, and the triangulations list the same cells in the
  same order.
- Lattices, cospherical and cocircular input: ties are broken by the
  exact input, on the alpha path as GUDHI breaks them; near-cospherical
  input gets its Delaunay triangulation. Values of simplices whose sweep
  was not monotone change (the repair is no longer needed).
- Nearly flat input that is not exactly flat (planes and lines with decimal
  coefficients, sheets thinner than about 1e-11 of their extent) is built
  at its exact rank: a 3D (or 2D) complex where the rank's tolerance built a
  2D (or 1D) one. In the alpha complex the extra simplices enter at very
  large values (2.3e23 and more on the 20-point example of report 33); in
  the Delaunay–Čech complex at their enclosing balls' radii. Building them
  costs far more (on 20,000 points of a decimal plane, 87 times the
  instructions of the 2D build).
- The k-fold cover on degenerate clouds: different redundant-site counts
  and refusal texts, and on its exact reference's lattice survey 597
  answered builds instead of 562; the jittered FCC and near-spherical
  corpus clouds now give the exact enumeration's mosaic.
- Weights spanning more than the double range (1e308 and -1e308 on the
  k-fold path) and coordinates near the largest double are accepted (no
  difference of weights or centring is formed); inputs whose exact lifted
  test could underflow in expansions are decided in integers instead of
  refused. A new refusal: weights whose bits reach below 2^-1074 once
  scaled with the coordinates.

Cost (native instructions of `weightedAlphaFiltration`, new / d95f2220,
`rust/tda-core/examples/alpha_instructions.rs`): uniform 1,000 / 10,000 /
100,000 points 0.9988 / 0.9952 / 0.9964 (the triangulation alone 1.0058 /
1.0066 / 1.0082: the filter's bound for the approximate heights), weighted
10,000 0.9954, the 20^3 grid 0.9850, 2,000 points on a sphere 0.9436 (every
lifted test passes the filter, and the new orthocentre stage certifies all
34,500), 20,000 exactly coplanar points 1.0809, and 20,000 points of a
decimal plane 87.36 (built in 3D now; see above).

### Changed: Čech and Delaunay–Čech values have a stated accuracy (2026-10-17)

Every value of the full Čech complex for points in dimension 1 to 4
(`cechComplex`, and `cechPersistence` above dimension 3) and of the
Delaunay–Čech complex (`delaunayCechComplex`, and `cechPersistence` in
dimension 1 to 3) is now within 2^-44 relatively of the radius of the
smallest ball enclosing the simplex's vertices, its nearest double outside
[2^-1021, 2^1023), and never NaN (`docs/NUMERICAL_CONTRACTS.md`, "Čech and
Delaunay–Čech filtration values"). The value rule is the one the builders
had: a simplex takes the ball of the first facet whose ball contains the
vertex it omits, else the ball through its vertices. Both steps are now
exact (`rust/tda-core/src/geometry/circumball.rs`): the containment test is
a double filter with proved bounds, then an exact sign (in double where that
is exact, in 768-bit stack integers, else in exact integers); the ball
through the vertices is the circumscribed ball, whose squared radius is a
quotient of sums of squared minors (Cauchy–Binet), computed in double with
an a-priori bound and one step of iterative refinement (the centre's exact
residual, a correction, the radius in double-double rounded once), in
double-double, or in exact integers rounded once.
Until now the test had a relative slack of 1e-10 and the ball came from
Welzl's algorithm with an elimination that dropped points at a relative
pivot of 1e-12. Against an exact rational reference
(`rust/tda-core/tests/exact_ball`, test-only `num-bigint`), on the corpus of
`rust/tda-core/tests/cech_accuracy.rs`: before, values outside the bound on
30 of 83 complexes (acute needle triangles 8,192 ulps off, a tetrahedron at
1e12 off by 1.5e-8, radii of 0 or `+Infinity` once squared lengths left the
double range); after, none, at most 2 ulps from the exact radius's nearest
double (at most 1 on the 1,919,522 values of the Delaunay–Čech benchmark
inputs, 90% of them that nearest double; the C++-derived values were at
most 4 ulps there). `typical_values_are_within_an_ulp_or_so` requires a
median of at most 1 ulp and a worst of at most 4 on uniform clouds and tori
in 1D to 4D (measured: median 0, worst 2).

Behaviour changes (rows in `docs/MIGRATION-0.3.md`, "Results that changed
after 0.3.0"):
- Values change in their last bits on general input. On the benchmark tori
  and on uniform clouds the filtration orders and the pairs are unchanged;
  on lattices and near-cospherical points the old values put exact ties in
  rounding order and gave other pairs (an integer 2^4 lattice in 4D, a
  0.1-spaced 3^3 lattice, 12 points within 1e-15 of a sphere); now the pairs
  are those of the exact radii's nearest doubles except where exact radii
  are closer than an ulp or so (the 0.1-spaced 3^3 lattice), and there the
  diagram is within the bound. The README's eight points on a circle die at
  exactly 1 in both complexes (0.9999999999999999 in the full one before).
- A simplex whose circumscribed radius exceeds its largest facet value by
  no more than the arithmetic's error bounds and two ulps takes that facet value (one of
  the values the contract allows), so a tie of an ideal configuration that
  the input's rounding split stays a tie instead of a class an ulp long
  (the icosahedron of `test/delaunay_cech.test.mjs`, E4).
- Coordinates whose differences go beyond about 2^±511: the radii were 0
  or `+Infinity` (the full Čech complex then kept every simplex up to its
  cap, or only the vertices), and NaN radii dropped simplices or made
  `delaunayCechComplex` and `cechPersistence` refuse with "delaunay_cech: an
  enclosing-ball radius is NaN"; now every radius is its nearest double and
  the refusal is gone.
- The circumscribed ball takes its vertices in lexicographic order of their
  coordinates, so the values do not depend on the numbering of the points.
- Dimension 5 and up keeps the old rule; no accuracy is stated there. The
  witness complex is unchanged (its values are not radii).

Every recorded fixture whose values changed was re-recorded in its own
commit with the old value kept (`before` in JSON, `# before` in text) and,
for the Rust fixtures, checked against the exact reference (two of them live
in their tests). Native instructions retired against d95f2220
(`/usr/bin/time -l`, input reading subtracted, best of 3, the noisy tori of
`benchmarks/python_comparison`): `cechComplex` at radius 0.35 on 200 points
and 0.15 on 2,000 0.998 / 1.001 of before, `delaunayCechComplex` 0.987 /
0.986, `cechPersistence` 0.983 / 0.990; a 10^3 integer grid (full Čech,
radius 1) 1.071, the same grid at step 0.1 1.736 (its ties go to the exact
containment test), a 20^3 grid (Delaunay–Čech) 1.085, 300 uniform points in
4D 1.009. Times: not measured. `dist/tda.wasm` is 1,438,014 bytes (gzip -9
536,107; brotli -q 11 411,917), 121,979 more than d95f2220's build; the
README now says about 1.4 MB. Report:
`research/rust-port-2026-10/35-cech-accuracy.md` of the TopoLab workspace.

### Changed: alpha and k-fold values have a stated accuracy (2026-10-17)

Every filtration value of the alpha complex (weighted or not) and of the
k-fold cover is now within 2^-44 relatively (at most 512 ulps) of the exact
value of the definition on the builder's simplices, the nearest double
outside the normal range, `+-Infinity` beyond the double range, and never
NaN (`docs/NUMERICAL_CONTRACTS.md`, "Alpha and k-fold filtration values").
The power sphere (`rust/tda-core/src/geometry/power_sphere.rs`) computes
each squared radius from closed forms in double with a proved error bound,
in double-double when the bound is not met, and in exact integer arithmetic
with a correctly rounded quotient when that is not met either; the Gabriel
tests are exact signs. Until now the radii came from an elimination on the
Gram system, ported from the C++: against an exact rational reference
(`rust/tda-core/tests/exact_reference`, test-only `num-bigint`) they were
off by up to 1.1e-6 relatively on 10,000 uniform points and 3.0e-5 on
100,000 (near-flat tetrahedra of the hull), and the k-fold radii by up to
2.9e-10 (33,010 ulps on lattices). Now: 37 and 55 ulps at most, 59
weighted, 0 on lattices and on the k-fold survey.

Behaviour changes (rows in `docs/MIGRATION-0.3.md`, "Results that changed
after 0.3.0"):
- Values change in their last bits on general input, more on near-flat,
  collinear or coplanar input. Diagrams of uniform clouds have the same
  pairs; on a 1e-6-thick sheet of 2,000 points the old values gave 3,903
  pairs where the exact values give 3,872, and the new ones give the exact
  pairs on every corpus input (`rust/tda-core/tests/filtration_accuracy.rs`).
- Input that was refused with a `RangeError` "weighted alpha complex: N
  filtration value(s) are NaN" is built: one weight near 2^1022 (the
  recorded cases have 3.9 * 2^1022 or 2^1022 on a lattice), weights near
  1e200 on a cloud of extent 1e-100, coordinates near 1e154 or 3e153. Each
  of its values is defined (the squared radius of a power sphere, which is
  a real number, or +inf where no sphere exists) and is returned as the
  nearest double: `+-Infinity` beyond the range, as most of them are. No
  value is NaN (`no_value_is_nan_on_extreme_inputs` in
  `rust/tda-core/tests/subnormal_values.rs`, `test/subnormal_values.test.mjs`,
  F16 of `test/alpha_oracle.test.mjs`). Values beyond the range compare
  equal, so their order among themselves is the documented tie order, not
  the exact values'. Code that caught the refusal can test for infinite
  values instead. Such input with fine coordinate bits is still refused by
  the triangulation's range check ("input outside the range of the exact
  predicates").
- On exactly coplanar input with three or more collinear points on the
  border of the hull, the 2D triangulation's zero-area triangles and their
  long edges are left out: they are not in the alpha complex (three
  collinear points have no common circle and no common point of their
  cells), and GUDHI's exact alpha complex does not list them
  (`rust/tda-core/tests/alpha_coplanar_gudhi.rs`). Before the contract they
  had finite values, from the sphere of two of the points.
- Values below 2^-1021 or above 2^1023 are rounded once from the exact
  value: the k-fold builder rounded them in the scaled cloud's units and
  again when scaling back, so an edge of (1/2 + 2^-56) 2^-1074 came out as
  0 instead of 2^-1074 (Codex's review; `tests/subnormal_values.rs`).
- The k-fold radii are computed from the input points, not the centred
  ones; the mosaics are unchanged.

Every recorded fixture whose values changed was re-recorded in its own
commit, with the old value kept (`before` in JSON, `# before` in TSV) and
checked against the exact reference. Native instructions retired against
54c731cd (`/usr/bin/time -l`, input reading subtracted, uniform clouds of
seed 2026): alpha on 1,000 / 10,000 / 100,000 points 0.9869 / 0.9898 /
0.9909 of before; weighted 10,000 (weights up to 1e-3) 1.1113, where the
radii that cancel against the weights need double-double (19,657 of them
on the 10,000-point cloud measured earlier the same day; running
error bounds before that tier halved those calls but cost as much as they
saved, and were not kept); a 20^3 grid 1.0280; k-fold on 100 and 1,000
points, k = 1 to 3, 1.0044 to 1.0212. Times: not measured. `dist/tda.wasm`
is 1,316,035 bytes (gzip -9 492,560), 71,670 more than 54c731cd's build
(1,244,365; gzip -9 463,556); the README now says about 1.3 MB. Report:
`research/rust-port-2026-10/33-filtration-accuracy.md` of the TopoLab
workspace.

### Performance: zigzag flat-record parsing (2026-10-17)

Reserve the five operation columns once instead of growing each as records
arrive. Validate integer fields by an exact saturating i32 round trip,
replacing floor and range comparisons. Outputs, refusal order and messages
are unchanged. On the retained 2,235-operation benchmark, native retired
instructions fall about 3.5–3.6%; this is not a claim about other workloads.
The allocation regression test is red on the old parser (55 calls) and green
with reservations (five). See `benchmarks/zigzag_regression/README.md` for
wasm timings, conditions and the limits of attributing the earlier regression.

### Fixed: wrong numbers on Rosetta for Linux (2026-10-17)

On Rosetta for Linux (Docker Desktop's linux/amd64 containers on Apple
silicon, and other Linux VMs that use Rosetta) the module returned wrong
values without an error: 4D full Čech complexes had other radii and other
simplices (a triangle's radius 0.43350958119006666 for 0.3920130904707605),
and `test/result_memory.test.mjs` was killed for memory. The fault is
Rosetta's: a scalar floating-point instruction that reads a register last
written by `movhlps`/`vmovhlps`, or by a VEX vector load (`vmovdqu`,
`vmovups`, ...), gets the value the register held before. V8 emits those
two for `f64x2.extract_lane` (lane 1; lane 0 of a v128 that was loaded or
reloaded), in Liftoff and TurboFan, with or without AVX. macOS's Rosetta
(x86-64 Node on an Apple-silicon Mac), x86-64 hardware, QEMU and arm64
execute them correctly.

`scripts/build_wasm.sh` now rewrites, after `wasm-opt`, each of the
module's 290 `f64x2.extract_lane k` into `i64x2.extract_lane k;
f64.reinterpret_i64` (`scripts/f64_lane_reads.mjs`), which V8 moves through
a general-purpose register. Both are bit moves, so no value changed on any
engine: every fixture passes unchanged. `dist/tda.wasm` grows by 290 bytes
to 1,244,290 (one byte per read); on Apple M2 Ultra in Node 24 the affected
workloads (4D Čech, Delaunay–Čech, alpha, Rips, ellipsoid Rips, k-fold,
Wasserstein, landscapes) retire between 0.29% fewer and 0.36% more
instructions (medians of 5 to 7 interleaved runs, Node's start-up
subtracted; Wasserstein of 300 pairs read +2.8% against a run-to-run
spread of 3.1%, and +0.02% at 1,500 pairs), with the same results;
wall-clock time was not measured (machine loaded). `test/rosetta_lane_reads.test.mjs`
checks that the shipped module has no floating-point lane read left, that
the rewrite keeps every bit (NaN payloads included) and the smallest 4D
inputs that went wrong; `scripts/rosetta_check.sh` (`npm run
test:rosetta`) runs a probe of both faults and the affected test files in a
linux/amd64 container, on demand. Report:
`research/rust-port-2026-10/30-rosetta-simd.md` of the TopoLab workspace.

### Changed: fewer copies when the triangulation prepares its input (2026-10-17)

Repeated positions are merged inside the row buffer the triangulation already
owns, and the rows are scaled in place, instead of copying them twice. Native
instructions retired per weighted triangulation (medians of three alternating
runs, `rust/tda-core/examples/triangulation_small.rs`): 65,729 → 63,144 at 10
sites (−3.9 %), 294,664 → 290,190 at 30, 1,492,295 → 1,483,354 at 100, and
5,436,947 → 5,417,189 at 300. Times: not measured. Every output is the same:
`rust/tda-core/tests/triangulation_small_order.rs` pins the tetrahedra in
order, the hidden flags and the alpha value bits on 4 to 64 sites, including
cospherical, coplanar and repeated points, recorded on bd46b276 before the
change. Weighted alpha at 10 sites still retires about 1.1× Geogram's
instructions (wall time 0.93×).

### Fixed: the release packing step failed at random (2026-10-17)

`scripts/pack_release_assets.sh` checked the bundle's listing with
`printf "$listing" | grep -qx` under `set -o pipefail`. `grep -q` exits at
its first match, `printf` then dies of SIGPIPE writing into the closed
pipe, and the script reported a packed file as missing. With a short
listing it took an unlucky schedule (the local gate failed so once on Node
24); with a listing past the 64 KiB pipe buffer it failed every time. The
check now reads the listing from a here-string; a test packs 3,000 extra
files.

### Tests: the six mutants that searches left alive (2026-10-17)

The six mutants report 24 listed as open now fail a test, each checked with
its mutant applied and built from the code's structure rather than found
by sampling: the weighted alpha sweep's `std::min` on `+0` against `-0`
(`rust/tda-core/tests/surviving_mutants.rs`), the ellipsoid fit's Jacobi
eigensolver stopped at 4 sweeps, the ellipsoidal Čech solver's ridge growth
(M5) and its 60 Frank-Wolfe halvings (M21), musl-math `exp`'s grouping of
the fourth-order term (e3) and `pow`'s order of the log low part. No source
changed. The constructions are in research/rust-port-2026-10 report 28.

### Changed: the engine-heavy cases that were slower in the wasm-bindgen module (2026-10-16)

At the switch, eight cases took 1.1 to 4.3% longer in the wasm-bindgen
module than in the Emscripten one (`benchmarks/bindgen_switch/results-2026-10-16/`).
Each had a cause of its own, found in profiles and in V8's arm64 machine
code of the two modules; each is fixed without changing an output (every
recorded fixture and `*_oracle` test passes unchanged; the 62 benchmark
cases equal on both modules):

- **`persistenceImage`**: the wasm-bindgen module's data starts after its
  1 MiB stack (stack-first), so the address of musl's `exp` table is above
  2^20, and V8 builds that constant with two instructions and an add for
  each of the two table loads of every `exp`. `musl_math::Exp` keeps the
  table's address in a local (the same code and table as `exp`; the musl
  oracle checks it on its whole corpus), and the image's loop uses it.
- **`ripsComplex`** and other small calls: every key of every result
  object was decoded from UTF-8 in JavaScript on every call; keys are now
  made once per instance. The cache is not borrowed while JavaScript runs,
  so a setter on `Object.prototype` that calls the package again while a
  result is built works (`test/reentrant_result_keys.test.mjs`; it trapped
  and unloaded the module in the first version of the cache).
- **`kFoldCover*`**: comparing integer rows called `memcmp`, a byte loop on
  `wasm32-unknown-unknown` where Emscripten's compared four bytes at a
  time; rows are now compared element by element (`slices::same`, also in
  the witness complex and the explicit complex's duplicate check).
- **`ellipsoids`**: the neighbour scan of the ellipsoid fit runs in a
  function of its own, specialised for 2D and 3D, instead of inside the
  fit's large body (where V8 spilled more of its values).
- **Build:** `wasm-opt` runs with `--low-memory-unused`, as emcc ran it
  (`scripts/build_wasm.sh` says why it is sound with the stack first);
  9,370 bytes smaller, speed within the noise.

Measured on a quiet machine (every run opened by three one-minute load
averages below 6 and kept only if the load stayed below 6; four runs each
side; `benchmarks/bindgen_switch/results-2026-10-16-gap/`), wasm-bindgen
over Emscripten, median of four runs (main `3eebd59f` in brackets):
`persistenceImage` 1,000 pairs 0.954 (1.039), `ellipsoidRipsComplex` 0.985
(1.009), `kFoldCoverComplex` 300 points 0.976 (1.008),
`kFoldCoverPersistence` 0.981 (1.009), `alphaPersistence` 20 points 0.945
(0.956, closed by the triangulation changes before this), `ellipsoids`
2,000 points 0.669 (1.019), `cechComplex` 12 points in 4D 0.987 (1.011),
`ripsComplex` 30 points 0.902 (0.989). No other case is above 1.01; startup
unchanged. Not changed and not measured separately: the allocator (Rust's
dlmalloc port: 6.7% of a 30-point `ripsComplex` call against 5.2% for
Emscripten's, in a profile taken under load). `dist/tda.wasm` 1,244,000
bytes (main 1,250,348; the timings were taken on the 1,243,797-byte build
before the key cache's borrow fix, which a quiet check found within the
noise on the small calls).

### Added: the browser tests run in Firefox too (2026-10-16)

`npm run test:browser` (also a ci-local step) now runs the packed package's
six pages in Playwright Firefox 157 besides Chrome and Playwright WebKit: no
bundler with an import map, `.wasm` served as `application/octet-stream`,
Vite, esbuild and webpack builds, and the bundle without the wasm files. All
six agree exactly with Node in Firefox, with no package change; the three
browsers together take 12 s on macOS arm64. A missing Firefox is skipped in
the default run, like WebKit; `--browsers firefox` alone requires it. GitHub
CI installs it too (not yet run on Linux).

### Fixed: the k-fold cover at the ends of the double range (2026-10-16)

`kFoldCoverComplex` and `kFoldCoverPersistence` squared and summed unscaled
coordinates, so the mosaic of `c X` was not the mosaic of `X` far from unit
scale. On 30 uniform points at k = 2: another complex at 1e-160 (3,578
simplices where every other scale gives 3,587: the level sweep's lifted
weights were subnormal), a refusal as "rank 0" from about 1e-162 and as
"rank 1" from about 1e155, and from about 1e153 cells whose squared radius
lies below the documented bound `4 diam^2` came out `+Infinity` (their power
spheres overflowed).

- **Change:** after the centring and the range check the builder multiplies
  the cloud by the power of two that brings its largest magnitude into
  [1, 2), builds there, and scales every value (and
  `diagnostics.squaredRadiusBound`) back by the square of that power, rounded
  once (musl's `scalbn`). The scaling is exact, and every step of the build is
  a sign or relative to the cloud's size, so where nothing overflowed or
  underflowed before the complex and its values are the same bits.
- **Evidence:** `rust/tda-core/tests/kfold_scales.rs`, red before the change:
  at power-of-two scales 2^-900 … 2^900 the same mosaic and simplices and
  every value the unit-scale value times `2^(2j)` rounded once (checked
  against an integer implementation), the same diagnostics; at decimal scales
  1e-175 … 1e200 the same mosaic and simplices.
- **Recorded fixtures:** 13 builds of `cpp_builder.tsv` (the C++ builder's,
  recording unchanged) are listed as deliberate differences in
  `kfold_cpp_builder.rs`: at 1e-150, 1e153 and 2^±400 or 2^-300 only
  `exactSignFallbacks` changes (the double guard of the side test, a
  degree-6 polynomial, underflowed or overflowed and sent 540 to 10,052 tests
  to the exact path; now 0, as at unit scale), at 1e153 also 47 cells that are
  now finite, at 2^±900 the refusals become the complexes of the other
  scales. 10 extreme-scale cases of `test/fixtures/kfold_port/oracle.json`
  are re-recorded, one commit each, the old entry under `before`: 7 change
  only `exactSignFallbacks` (also at 1e-100 and 1e100), 1e153 also 14 cells
  now finite (170 → 156 clamped, the unit-scale count), 1e155 and 1e160 a
  refusal into the unit-scale complex, and 1e-160, which the entry below sent
  to the exact enumeration (3,587 simplices, values computed at 1e-160: 107
  clamped cells, 167 pairs), now takes the unit-scale values scaled back (156
  clamped, 155 pairs; the same simplices). `before` keeps the C++ recording
  (record.mjs keeps the earliest); the intermediate entry is in commit
  `fe663ed7`'s history.

### Tests: mutants earlier mutation passes left alive (2026-10-16)

Eleven mutants that no test caught (reports 07, 11, 13 and 18 and the box
and ellipsoidal Čech `RESULTS.md` under `benchmarks/`) now fail a test, each
checked with its mutant applied: the power sphere's residual scale, the
k-fold rank test at its tolerance, the MIR stopping test at equality, the
sticky bit of a subnormal binary128 product, the box filtration's five
thresholds (inputs that hit each one to the bit), and two regroupings in
musl-math's `log` and `hypot` (arguments where each rounds the other way). The box filtration's size
check moved into `extents_fit` (same arithmetic) so that its bound can be
tested without a 2 GiB buffer. The list, with the mutants argued equivalent
and those still open, is research/rust-port-2026-10 report 24.

### Fixed: the k-fold cover at k >= 2 on exactly degenerate input (2026-10-16)

`kFoldCoverComplex` and `kFoldCoverPersistence` answered some exactly
degenerate clouds at k >= 2 with a complex that is not the order-k Delaunay
mosaic: holes, overlapping or zero-volume tetrahedra, vertices that are no
k-subset with a 3-dimensional order-k Voronoi domain, wrong values, and Euler
characteristics up to 15 (spurious homology that never dies). The level sweep
splits a non-simplicial cell (five or more cospherical points, four coplanar
ones) once per level, each level by its own symbolic perturbation, and the
splits do not fit together. The smallest case: five cospherical integer points
at k = 2, whose order-2 cell the complex covered four fifths of.

- **Evidence:** `rust/tda-core/tests/kfold_exact_reference.rs`, an exact
  reference written from the definition (order-k Voronoi domains; the radius
  as the smallest k-th-neighbour distance over the closed dual face) in checked
  integer arithmetic, compared with the builder on integer grids, cube corners,
  a circle with apexes and seeded lattice and integer-sphere subsets: vertex
  set, cells tiled by tetrahedra with disjoint interiors and exact volumes,
  meeting face to face, closedness, Euler characteristic, and every value
  against the correctly rounded radius. On
  1,509 such clouds at k = 1 to 5 the sweep answered 2,574 builds, 522 of them
  wrong (all at k >= 2); k = 1 matched the definition everywhere.
- **Change:** at k >= 2 the sweep checks its first-generation cells with exact
  signs (each is a rhomboid: `A_on` spans a sphere with `A_in` strictly inside;
  no two neighbouring cells below level k lie on one sphere) and otherwise lets
  the exact enumeration decide, which answers or refuses as before ("exactly
  cospherical points"). On the same corpus: 436 of the 522 are now refused,
  86 answered by the exact enumeration with the definition's mosaic, 5 builds
  that were right are now refused, and no answer differs from the definition.
  Refusals the sweep made before keep their text (a redundant site found at a
  later level still reports first).
- **Recorded fixtures:** two builds of `rust/tda-core/tests/fixtures/kfold/cpp_builder.tsv`
  (recorded from the C++ builder, Euler characteristics 3 and 11) are listed as
  deliberate differences in `kfold_cpp_builder.rs`, the recording unchanged;
  `uniform 30 scaled 1e-160 k=2` of `test/fixtures/kfold_port/oracle.json` is
  re-recorded (old entry under `before`): at that scale the lifted weights
  underflow, the sweep returned 3,578 simplices, and the exact enumeration now
  returns the 3,587 of the same cloud at unit scale.
- **Cost:** natively, +1.9% instructions on 1,000 uniform points at k = 3 and
  +2.7% on 100 at k = 8 (not timed: machine load above 6).

### Changed: fewer instructions in the 1D Delaunay–Čech path, the filtration order and the triangulations (2026-10-16)

Every output is the same, bit for bit: the recorded fixtures, the native
differential against the C++ builders (`archive/cpp:benchmarks/alpha_dcech`,
12 inputs, run before the C++ left main),
and a native differential of the 2D and 3D triangulations against the
previous commit (1,480 triangulations, tetrahedra and triangles in the same
order, hidden flags). Counts below are instructions retired, natively
(macOS arm64), outputs checked equal first. **Times: not measured** (load
averages above 6); cycle counts, taken under that load, point the same way.

- **1D Delaunay–Čech** (`alpha/delaunay_cech.rs`, `alpha/frame.rs`). The line
  is sorted with the filtration order's stable radix sort on precomputed keys
  instead of a comparison sort that computed two keys per comparison, and the
  affine frame of the padded 1D input (`affine_frame_x_axis`) skips the
  residual pass whose residuals are all +0 there (since the rank fix the frame
  ran it twice on large inputs). 100,000 points, Rust over the C++: 1.54
  before, 0.91 after (cycles 0.63).
- **Filtration order** (`alpha/order.rs`, all alpha and Delaunay–Čech
  builds). The radix passes index fixed-size counter tables (no bounds
  checks), and up to 4,096 keys are sorted as packed `u128` (key, position)
  instead of (u64, u32) rows up to 384. Same stable sort. 1-5 % fewer
  instructions per build.
- **3D triangulation** (`triangulation/delaunay3.rs`, new `glue.rs`). The new
  tetrahedra of a cavity are glued through a hash table instead of a sort of
  their edge keys; sites keep coordinates and height in one record, and
  tetrahedra vertices and neighbours in one record; one array marks the
  visited tetrahedra; the walk keeps the orientations it computed at the
  tetrahedron it stops in. The 2D triangulation glues through the same table.
  Against the Geogram code the triangulation replaced (restored in a scratch
  directory, same inputs, same outputs): weighted alpha 100,000 sites 1.15
  before, 0.88 after; uniform alpha 10,000 and 100,000 1.12 and 1.13 before,
  0.84 and 0.85 after; Delaunay–Čech path 0.67 to 0.82 from 300 sites; 10
  sites 0.97 to 1.15.

### Fixed: a trap of the ladder engine unloads it and is reported (2026-10-16)

`@topolab/tda-wasm/ladder` had no recovery from a trap (an allocation
failure or a Rust panic aborts the WebAssembly module): the caller got a
bare `RuntimeError` and the damaged instance stayed loaded; a trap while a
result was read made the wrapper call `free()` in the trapped instance, and
the caller got "attempted to take ownership of Rust value while it was
borrowed" instead.

- **Now** (`src/ladder.ts`), as for the package root since the
  wasm-bindgen switch: a trap unloads the engine without calling into it
  again, the object being read is abandoned with wasm-bindgen's
  `__destroy_into_raw()` (no `free()` and no finalizer left armed for the
  trapped instance), and the caller gets an `Error`
  "@topolab/tda-wasm/ladder: the engine trapped (…); the module was
  unloaded, call load() again"; the next `load()` instantiates the engine
  afresh.
- **Checked** by `test/ladder_trap.test.mjs` with real traps (allocation
  pressure through the instance's `__wbindgen_malloc`): inside an engine
  call and while a result is copied out; red before the change. Every
  other result and refusal is unchanged (`test/ladder.test.mjs` and the
  ladder fixtures pass as they are).

### Removed: the C and C++ sources; main is Rust only (2026-10-16)

The repository tracks no C or C++ file. What left main is on the branch
`archive/cpp`, tag `archive/cpp-2026-10-16` (`git show
archive/cpp:<path>`):

- `test/native/` (the C++ oracles of the Rust ports, their 333 native tests,
  `run.sh`, the fixture headers and recorders, the coupled alpha Emscripten
  drivers) and `rust/tda-core-c` (the C ABI crate the native tests linked;
  removed from the workspace and as `rust/tda-wasm`'s dev-dependency);
- the C++ benchmark harnesses: `benchmarks/alpha_dcech/{bench,record_cpp}.cpp`
  with `run.sh` and `instr.sh`, `benchmarks/rust_{box,ellipsoid,
  ellipsoid_cech,voc,wing}/differential.cpp` with their `run.sh`,
  `benchmarks/rust_kfold/bench.cpp` with `run.sh`,
  `benchmarks/rust_representations/differential.cpp`,
  `benchmarks/landscape/kernels.cpp`, and the whole cross-language harness
  `benchmarks/cross_language/` (it compares against other projects' C++
  libraries, so it has no replacement on main; `benchmarks/README.md` says
  where each harness is);
- `rust/musl-math-oracle/emscripten/` (the emcc recorders of musl's
  results and tables; the fixtures they wrote stay);
- the `native` step of `scripts/ci-local.sh` and CI.

What main keeps: the fixtures recorded from the C++ (the entry below) and
the tests that check them in `cargo test --workspace`.
`scripts/check_no_cpp.sh`, run by `scripts/ci-local.sh` and CI, fails when a
C or C++ file is tracked again (`test/no_cpp.test.mjs` checks the check).
The Python generators moved beside their fixtures:
`test/native/gen_ellipsoid_fixture.py` to
`rust/tda-core/tests/fixtures/ellipsoid/` and
`test/native/gen_kfold_fixture.py` to `rust/tda-core/tests/fixtures/kfold/`
(writing `rhomboidtiling.txt`; `scripts/generate_kfold_live_oracles.py`
loads it from there). `test/native/box_filtration_brute_force_verify.py`
was dropped: it checked nothing (its check function returned an empty list
and was never called); the box filtration's independent oracles are
`rust/tda-core/tests/box_oracles_from_native.rs` and
`src/boxes/native_oracles.rs`. `rust/tda-wasm`'s test
`js_number_is_tda_core_c_s` is replaced by the two recorded-fixture tests
of the entry below. Docs (README, CONTRIBUTING, SPEC, WASM_HONESTY,
THIRD_PARTY_LICENSES, docs/, the benchmark records, source comments) name
the archived files as `archive/cpp:<path>` and the tests that replace them;
no licence notice was removed, since every one still covers a file on main
(the Rust ports derive from the same sources).

### Tests: the C++ oracles recorded as fixtures, before the C++ leaves main (2026-10-16)

Every test of `test/native` (333) and every C++ differential under
`benchmarks/` was audited for a recorded fixture that pins the shipped Rust
on the same inputs (research report 22). Where none did, the C++ (or GUDHI,
or the CGAL-build data kept in C++ headers) was recorded now, and checked by
new tests in `cargo test --workspace` that need no C++:

- **Recorded from the C++** (recorders in `test/native/record_*.cpp`):
  `rust/tda-core/tests/fixtures/{alpha_native,cech_dcech,ellipsoid,
  geometry_witness,representations_cpp}/` and
  `fixtures/kfold/cpp_native_extra.tsv`; **from GUDHI**:
  `fixtures/alpha_native/gudhi_alpha.tsv` (C++ headers) and
  `fixtures/persistence_gudhi/cases.txt` (Python GUDHI 3.12.0); **moved
  from C++ headers**: the CGAL-build alpha, Čech and witness values, the
  ellipsoid reference-implementation and ellphi values, the rhomboidtiling
  k-fold data (`fixtures/kfold/rhomboidtiling.txt`).
- **Ported to Rust**: the property tests (spheres, triangulation, kd-tree,
  sampling, witness, wing, box, ellipsoid, ellipsoidal Čech, coupled alpha,
  k-fold, radix order, reducer), with the C++ tests' generators and
  tolerances.
- `rust/tda-wasm`'s `js_number` is pinned to a recording of tda-core-c's
  and to Node's `String(x)`: they differ on 4 of 20,018 inputs, ties at
  the 17th significant digit where ECMAScript takes the even digit (not
  changed; ot-wasm spells the same way).

### Added: browser and bundler tests; fixed: the package could not be bundled for a browser (2026-10-16)

`npm run test:browser` packs the package (`npm pack`), installs the tarball
into a temporary directory and runs the same calls (`load()` from the default
URL and from bytes, a view, a compiled module, a `Response`, a promise, a URL,
a `Request`; `version()`; Rips, alpha, cubical, Wasserstein, bottleneck,
prepared complexes; `unload()` and `load()` again; a load overtaken by
`unload()`; engine, argument and type refusals; nine wrong sources; the ladder
engine) in Node and in headless Chrome and Playwright's WebKit, on pages that
load the package without a bundler and pages built by Vite 8, esbuild 0.28
and webpack 5. Every result is compared with Node's exactly (`Object.is`,
element by element; arrays over 4,096 elements by a digest of their bytes).
About 10 s. `scripts/ci-local.sh` runs it on Node 24 and 22.

- **Fixed:** `dist/source.js` contained `import('node:fs/promises')`, which
  stopped esbuild ("Could not resolve"), failed webpack 5
  (`UnhandledSchemeError`) and made Vite warn that the module was
  externalized, in every browser bundle of the package. It now reaches
  `fs/promises` through `process.getBuiltinModule` (Node 22.3 and later) or a
  specifier built at run time, so no bundler sees it. `test/browser_harness.test.mjs`
  checks that no file under `dist/` names a Node module.
- **Documented:** esbuild does not emit `tda.wasm`; copy it next to the
  bundle (README, "Loading the WebAssembly module").
- New devDependencies, pinned: `playwright` 1.64.1, `vite` 8.3.4, `esbuild`
  0.28.2, `webpack` 5.112.0.

### Fixed: housekeeping after the switch to wasm-bindgen (2026-10-16)

- **`node --test` is gone from the scripts.** `test:persistence`, `test:rips`,
  `test:ellipsoid`, `test:ellipsoid-cech`, `test:mapper`, `test:ladder`,
  `coverage:ts`, `scripts/check_python_oracles.py` and the README's per-file
  commands run test files through `scripts/run_test_files.mjs`, which needed
  no new option: `c8` around the runner collects the children's coverage
  (`coverage:ts`: 95 files, 4,437 pass, 94.89% of lines). Tests in
  `test/run_test_files.test.mjs` fail if a package.json script, a script
  under `scripts/` or the README's Testing section uses `node --test` again,
  and check that `c8` sees the code the runner's children ran.
- **The `release-assets` job packs the licences that exist.** It failed at
  `test -n "$licences"` because `THIRD_PARTY_LICENSES.md` names no
  `third_party/` licence file since Geogram was removed. The packing is now
  `scripts/pack_release_assets.sh` (dist, `LICENSE`, `THIRD_PARTY_LICENSES.md`,
  plus any `third_party/…LICENSE…` file the document names, which must then
  exist; a missing file stops the script with its name), tested in
  `test/release_assets.test.mjs`, and `scripts/ci-local.sh` runs it as the
  step `release_assets_pack`. Only the upload (`gh release upload`) is not
  run locally.
- **Benchmark harnesses and doc comments describe the current module.** Every
  JavaScript harness under `benchmarks/` (the C++ ones excepted) was run once;
  none used the Emscripten module. Comments that cited
  `src/persistent_cohomology.cpp`, `src/geom/zigzag_fast.hpp`, Embind or the
  Emscripten heap now name `rust/tda-wasm/src/api*.rs` and
  `rust/tda-core/src/…`. `test/benchmark_harnesses.test.mjs` fails if a
  harness stops parsing, imports a file that does not exist or refers to the
  Emscripten module as if it were still built. No code behaviour changes.

### Changed: the package ships the wasm-bindgen module; Emscripten and the C++ glue are gone (2026-10-16)

`dist/tda.wasm` is now `rust/tda-wasm` built with wasm-bindgen for
`wasm32-unknown-unknown` (`scripts/build_wasm.sh`), with its glue in
`dist/pkg/tda_wasm.js`; `src/load.ts` loads it. No public API changes: the
same functions, arguments, results and refusals (the entry below: every
outcome identical on the whole suite before the switch; after it, every
recorded fixture and `*_oracle` test passes unchanged).

- **Removed:** `src/persistent_cohomology.cpp` (the Embind glue),
  `scripts/build_ph.sh`, the Emscripten steps of CI and
  `scripts/ci-local.sh`, `npm run coverage:cpp` and its driver, and the
  parity harness (`scripts/build_wasm_bindgen.sh`,
  `scripts/test_wasm_bindgen.sh`, `rust/tda-wasm/js/`,
  `test/bindgen-scope.json`), which compared two modules and has one left.
  The two raw edge corpora moved to `test/raw_edges.test.mjs` and
  `test/raw_builders.test.mjs` and run in `npm test`: no input traps.
- **Kept for the C++ oracles:** `test/native` (now also holding
  `regular_triangulation.hpp` and `rust_geometry.hpp`, moved from
  `src/geom/`) and `rust/tda-core-c`, its native C ABI; no module links it.
- **Size** (release, measured; the Emscripten module built from the same
  tree): `dist/tda.wasm` 1,253,156 bytes (gzip -9 465,360; brotli -q 11
  359,194) against 1,351,223 (511,331; 392,763); glue 37,770 bytes (gzip -9
  4,644) against 99,519 (25,435). Initial memory 18 pages against 259.
- **Tests rewritten for the module** (each tested something of the
  Emscripten module): `audit_regressions` (the exception helpers: now the
  module throws the final error itself), `wrapper_error_paths` E3 (decoded
  and freed once: now `call()` hands on the very error),
  `readme_contract` (the size, about 1.25 MB, and the files the README
  names), `package_smoke` (`dist/pkg/tda_wasm.js` in the tarball,
  `dist/tda.mjs` and the C++ not), `global_module` (the glue it reads),
  `exports` (private paths).
- **Not checked:** browsers, bundlers and iOS; CI and `ci-local.sh` test
  Node 22 and 24 only. Performance: see
  `benchmarks/bindgen_switch/` (both modules, every public function).

### Changed: the wasm-bindgen module binds every entry point, each load gets its own instance (2026-10-16)

The wasm-bindgen module (`rust/tda-wasm`, built into `dist-bindgen/`, not
shipped yet) now binds all 42 entry points the Emscripten module registers:
since this change also weighted alpha, Delaunay–Čech, `cechPipeline` in
dimensions 1 to 3, the k-fold cover, both ellipsoid complexes, the wing
complex, the box filtration (flat and fused forms), both drawing geometries
and the `getPersistentPairs` test hook.

- **Parity gate** (`scripts/test_wasm_bindgen.sh parity`): it fails unless
  the scope lists exactly the Emscripten module's Embind names, every one is
  called, and every outcome is identical. There is no longer a list of
  declined calls or of allowed differences. Whole suite plus the raw edge
  corpora (`test/bindgen/raw_edges.test.mjs`, new
  `test/bindgen/builders.test.mjs`): 50,405 calls, 30,300 equal results and
  20,105 equal refusals, 0 differences (`ci-local.sh`, Node 24 and 22).
- **The module alone** runs the whole suite (95 files, 4,434 tests) less six
  tests of the Emscripten module itself, each named with its reason in
  `test/bindgen-scope.json` (`shadowExceptions`).
- **Embind vectors are gone from the module's interface**:
  `computeEllipsoidGeometry`, `computeWingGeometry` and `getPersistentPairs`
  take typed arrays and return a `Float64Array` (or one object of typed
  arrays), like every other entry point. `ellipsoids()`, `wings()` and their
  results are unchanged.
- **One module object per instance**: the wasm-bindgen glue is wrapped in a
  factory (`__tda_create()`), so every `load()` has its own instance, as with
  Embind; a module object kept across `unload()` keeps working
  (`test/prepared.test.mjs` "unload invalidates every handle" now passes on
  this module).
- `scripts/run_test_files.mjs --skip-tests FILE PATTERN` leaves out named
  tests of one file.

### Changed: `rust/ot-diagram` is ot-core's again, with no exception (2026-10-16)

ot-wasm took musl's `pow` in its persistence distances (ot-wasm PR #12), so
`rust/ot-diagram` is again a verbatim copy of ot-core, now at ot-wasm
`7196ec8`; `UPSTREAM.json` no longer records `persistence.rs` as "ahead", and
`scripts/sync-ot-diagram.mjs --compare` passes against ot-wasm main.
`diagramWasserstein` has the same bits and matchings in both packages
(ot-wasm's fixture `test/fixtures/diagram_wasserstein_bits.json`, 1,410
results recorded from this package).

- `emd.rs` and `emd/assignment.rs` take ot-core's changes since `cda103c`:
  the transport-plan certificate moved to ot-core's `certificate` module,
  which is not copied, and only ot-core's unit tests changed with it. The
  code this package runs is unchanged: same outputs, same module.
- `rust/ot-diagram/Cargo.toml` sets `bench = false` beside `test = false`,
  so `cargo clippy --all-targets` does not build ot-core's unit tests.
- No API change, so no migration row.

### Changed: the enclosing ball, the power sphere and the Delaunay–Čech value pass are specialised by size (2026-10-16)

The Rust geometry under the alpha and Delaunay–Čech builders (from the Čech
port) solved its small linear systems in loops over a runtime size, where the
C++ it replaced instantiated templates per size. `geometry/ball.rs`
(`circumsphere_k::<D, K>`), `geometry/power_sphere.rs` (`sphere_k::<K>`) and
`geometry/cech.rs` (`values_fixed::<D>` for dimensions 1 to 3) now dispatch
once on the size. The operations and their order are unchanged: every output
is the same, bit for bit (the native differentials against the C++, the
recorded C++ corpus, and 6,000 module calls against the previous build).

- **Instructions retired per build**, Rust over the C++ on the same inputs
  (`benchmarks/alpha_dcech/instr.sh`, native, outputs checked equal first;
  instruction counts, not times): alpha 1.07–1.19 before, 1.03–1.08 after;
  Delaunay–Čech in 2D and 3D 1.15–1.21 before, 1.06–1.07 after; 1D 1.6
  (the sort's instruction count; the reviewer's indicative times there were
  0.79–0.85 of the C++). **Times: not measured** (load averages above 6).
- `dist/tda.wasm` is 1,342,147 bytes (gzip -9 509,001), 9,210 more (the
  instantiations per size).

### Fixed: a few points far from the origin get their affine rank (2026-10-16)

The weighted alpha and Delaunay–Čech builders measure the affine rank of the
input with a flatness tolerance of 1e-11 of the cloud's extent, about the
centroid. The centroid is rounded to the resolution of the coordinates, so
for points near 1e7–1e8 with an extent near 1 it lies about 1e-8 off their
affine hull, far above the tolerance, and the rank came out too high: three
points in 3D were called full rank (`alphaComplex` and `delaunayCechComplex`
refused with "full-rank input produced no tetrahedra (unexpected)"), two
points in the plane a plane ("planar input produced no triangles
(unexpected)"), and two points in 3D lost their edge in `alphaComplex`.

- **Now** (`rust/tda-core/src/alpha/frame.rs`), where the centroid's
  rounding can reach a hundredth of the tolerance, the rank is measured a
  second time about one of the points (through which the affine hull passes
  exactly), on the same power-of-two-scaled coordinates as the first
  measurement (the scaling of the entry "inputs beyond the range of the exact
  predicates are refused" below) and with the same tolerance, and capped at n − 1; where that rank
  differs it is used. Everywhere else the centroid frame is kept, and with it
  every result of the previous builders, bit for bit.
- **Checked against exact arithmetic.** `test/alpha_rank_far.test.mjs`
  compares the complexes of 2 and 3 points near 1e7 to 1.5e8 (2D and 3D,
  alpha and Delaunay–Čech, 240 inputs, and the three refused inputs of the
  recorded C++ corpus) with their exact Delaunay triangulation and exact
  values in rationals: it failed before the change (refusals, a lost edge)
  and passes now. Thin but full-rank tetrahedra and triangles (thickness from
  1e-9 to 1e-4 of the extent, at offsets 0 to 1e8) stay full rank; the unit
  tests check the rank against `exact_affine_rank` (exact predicates) on
  4,000 far-from-origin inputs and the tolerance's band on both sides at
  offsets 0 to 1e8.
- **What changed in recorded results.** No public fixture changed. Of the
  C++'s recorded corpus (`rust/tda-core/tests/fixtures/alpha_dcech`), 17 of
  3,350 cases changed, each to the exact rank (8 refusals that now succeed;
  9 complexes now of a lower, exact rank: clouds offset by 1e6 to 1e8, and
  copies of one point at rank 0); the native differential against the C++ shows 204 such cases in
  40,000, all at the exact rank and none other. Nine far-from-origin cases are
  appended to `test/fixtures/alpha_dcech`.
- The alpha values of such inputs are as accurate as the coordinates allow
  (a power sphere's centre is held in absolute coordinates, as before: an
  absolute error of about 2 sqrt(r2) ulp(max |x|) in a squared radius r2);
  the Delaunay–Čech values are computed relative to a vertex.
- `dist/tda.wasm` is 1,332,937 bytes (gzip -9 504,889), 995 more.
- Row added to `docs/MIGRATION-0.3.md` ("Results that changed after 0.3.0").

### Changed: the weighted alpha and Delaunay–Čech complexes are Rust from points to persistence (2026-10-15)

`alphaComplex`, `alphaPersistence`, `delaunayCechComplex` and
`cechPersistence` for points in dimension 1 to 3 run in the Rust core
(`rust/tda-core/src/alpha`, through `rust/tda-core-c/src/alpha.rs`): the
entry points' checks, the affine rank detection, the regular triangulation
(called in Rust: no C ABI round trip, no copy of the triangulation), the
weighted alpha sweep, the Delaunay–Čech values, the documented order with the
cutoff and the dimension cap, and the reducer on the builder's arrays in
place. `src/geom/alpha_complex.hpp` and `src/geom/delaunay_cech.hpp` move to
`test/native` as the native tests' oracles.

- **Same output, bit for bit.** Ported operation for operation: no FMA, the
  same sums in the same order, C++ `std::min`/`std::max` semantics where NaN
  can reach them, NaN as the sweep's "unassigned" mark, the same sorts' keys
  and tie rules. `test/alpha_dcech_oracle.test.mjs` compares 167 public cases
  and 83 calls of the module's entry points recorded from the C++ build
  (every simplex and value bit, the diagrams over Z/2 and Z/3, the
  pipeline's raw pairs, 49 refusals with class and text): all equal.
  `test/native/test_rust_alpha_dcech.cpp` compares the Rust with the C++ on
  seeded corpora of every kind (the whole filtration before the cutoff, the
  order, the counters, the refusals, and the diagrams against the C++
  reducer); `rust/tda-core/tests/alpha_dcech_fixtures.rs` holds 3,350 outputs of
  the C++ recorded as a fixture, so the check survives the C++. Counts at scale in
  `research/rust-port-2026-10/12-port-alpha-dcech.md`
  of the TopoLab workspace.
- **Errors are unchanged**: the same texts in the same order of checks, as
  `RangeError` (a size limit or an engine failure as `Error`).
- The C ABI loses `tda_ranked_persistence` (the reducer reading C++ arrays),
  `tda_cech_check` and `tda_cech_ball_values` (the Čech checks and value rule
  for the C++ Delaunay–Čech builder): nothing calls them any more.
- `dist/tda.wasm` is 25,172 bytes smaller than the same tree with the C++
  builders (1,357,114 to 1,331,942; gzip -9 509,189 to 504,530).

### Fixed: collinear `alphaComplex` keeps the smallest index of equal copies; the alpha builder refuses non-finite input (2026-10-15)

Two results of the C++ weighted alpha builder depended on the C++ standard
library rather than on the input. Both are fixed in the C++ first, so that
the Rust port that follows can be held to it bit for bit.

- **Collinear input with points equal in position and weight.** The 1D path
  sorted the points by position and decreasing weight with `std::sort`,
  which is not stable, and kept the first of each run: which copy became the
  vertex was whatever libc++'s introsort left first (above 30 points it is
  not an insertion sort). The sort now breaks the tie by index, so the
  smallest index is the vertex, the rule of the 2D and 3D paths. The
  simplices name other vertex ids, and values can move in the last bits,
  because a power sphere is computed relative to the lowest-numbered vertex
  of the simplex. Two cases added to `test/fixtures/alpha_dcech` (recorded
  from the unmodified build first) are re-recorded with the reason: 80 and
  70 points on 10 integer positions, the same simplex counts, other vertex
  ids, diagrams equal up to the last bits. No other recorded fixture moves.
- **Non-finite coordinates or weights** are refused by the builder
  (`weighted_alpha_complex_3d: coordinates and weights must be finite`),
  where a NaN coordinate collapsed the rank detection to a single vertex, an
  infinite one to a line of NaN positions (a complex that meant nothing, in
  an order the sort left unspecified), and a non-finite weight was refused
  by the 2D and 3D triangulations with their own text. The TypeScript API
  refused all of these already, so only the module's own entry points see
  the change: eight module cases of the oracle are re-recorded with the
  reason (four complexes became refusals, four refusals changed text).
- Row added to `docs/MIGRATION-0.3.md` ("Results that changed after 0.3.0").

### Changed: the wing complex runs in the Rust core (2026-10-15)

`wings`, `wingComplex` and `wingPersistence` run `rust/tda-core/src/wing`, a
port of the C++ builder (`src/geom/wing_complex.hpp`, now
`test/native/wing_complex.hpp`, kept as a test oracle and not built into the
module) operation for operation: the entry checks, the normal estimate
(neighbours by (squared distance, index), the Kåsa circle fit, the PCA
fallback), the analytic pair births and the flag expansion. `sin` and `cos`
come from the `libm` crate, a port of the musl code the Emscripten build of
the C++ linked, so a native build gives the module's bits too.

- **No API change.** Same functions, options, fields, orders and messages.
- **Same results, bit for bit.** Evidence: an oracle recorded from the C++
  builder through the public API before the port
  (`test/wing_oracle.test.mjs`: 183 cases, 10 engine and 7 TypeScript
  refusals; every number compared by its bits), the same file read by the
  Rust test `rust/tda-core/tests/wing_fixtures.rs` natively, and the native
  differential in `benchmarks/rust_wing/` (`RESULTS.md`).
- `rust/tda-core` now depends on `libm` 0.2.16 (MIT OR Apache-2.0), listed in
  `THIRD_PARTY_LICENSES.md`.
- **Out of memory is a refusal.** When the kept pair births do not fit in
  memory, `wingComplex` and `wingPersistence` throw an `Error`, "input too
  large: wing_complex: the pair births of N points do not fit in memory (M
  kept so far); set maxEpsilon or use fewer points", where the C++ threw
  `std::bad_alloc` (an `Error` with that text); the module stays usable.
  Migration row in `docs/MIGRATION-0.3.md`.
- **Large clouds with a cutoff now build.** The C++ reserved room for every
  pair (n²/2 edges of 16 bytes) before computing any birth, whatever
  `maxEpsilon` was, so from about 16,000 points (calculated: n²/2 · 16 B
  passes the module's 2 GiB at n = 16,384; not run) it threw
  `std::bad_alloc`. The Rust builder keeps only the births at or below
  `maxEpsilon`, so such a cloud builds when the kept edges fit (more than
  2^25 of them is the flag builder's "input too large" refusal), at the cost
  of computing all n²/2 births first (minutes at that size). Migration row
  in `docs/MIGRATION-0.3.md`.

### Changed: the ellipsoidal Čech complex runs in the Rust core (2026-10-15)

`ellipsoidCechComplex` and `ellipsoidCechPersistence` build the nerve in
`rust/tda-core/src/ellipsoid/cech.rs`, a port of
`src/geom/ellipsoid_cech.hpp`, operation for operation: the Rips-type
builder's edges verbatim, the clique candidates, the witness inheritance
from the parent, the minimal-intersection-radius dual solve (projected
Newton with its purge and ridge retries, the projection snap, backtracking,
Frank-Wolfe, the certified enclosure, the reduction to (d+1)-subsets), the
closure and facet repair, the cutoff, the halving to the radius scale and
the explicit complex. Both ellipsoid headers moved to `test/native` as test
oracles; no ellipsoid C++ is compiled into the module any more.

- **No API change; same results, bit for bit.** The 67 cases recorded from
  the C++ builder through the API (`test/ellipsoid_cech_oracle.test.mjs`:
  every value as its bits, every refusal's class and message, including the
  engine's refusal of `maxSimplexDim` 16) pass unchanged, and
  `rust/tda-core/tests/ellipsoid_fixtures.rs` checks the same file natively.
  The native differential against the C++ (`benchmarks/rust_ellipsoid_cech`,
  `RESULTS.md`): 100,000 MIR families with every field of the certificate
  and 10,000 whole complexes (258.9 million simplices) identical, and the
  argument edge cases. No timing is published (the machine was never quiet).
- The clique expansion is the shared nerve enumerator
  (`rust/tda-core/src/geometry/nerve.rs`, which the full Čech complex uses
  too) with this builder's rules: inheritance from the parent only, closure
  checked after the value, the cutoff "not above".

### Fixed: the test scripts run each file without `node --test` (2026-10-16)

`npm test` and `scripts/test_wasm_bindgen.sh` (shadow and parity) run the
test files through `scripts/run_test_files.mjs`: one `node <file>` process
per file, at most `availableParallelism() - 1` at once, each file's output
printed whole in the order given, exit 1 when any process exits non-zero.
The parent of `node --test` reads its children's reports as v8-serialized
frames over stdout, and in Node 22 (every release so far) and Node 24 before
24.18.0 it fails a file with "Unable to deserialize cloned data due to
invalid or unsupported version." (or never finishes) when a pipe read ends
right after a frame's 6-byte prefix and that frame's length is 255 mod 256
(nodejs/node#62704). That happened once in `ci-local.sh` on 2026-10-16. Test
files and results are unchanged; `ci-local.sh` now prints the runner's totals.

### Changed: the ellipsoids and the Rips-type ellipsoid complex run in the Rust core (2026-10-15)

`ellipsoids`, `ellipsoidRipsComplex` and `ellipsoidRipsPersistence` fit the
ellipsoids, solve the pair births and build the complex in
`rust/tda-core/src/ellipsoid`, a port of `src/geom/ellipsoid_complex.hpp`,
operation for operation: the k nearest neighbours by (squared distance,
index), the PCA in neighbour order, the 2x2 closed form and the 3x3 cyclic
Jacobi, the Cholesky factors and solves, the Illinois iteration with its
certified enclosure, the cutoff's pruning bound, then the core's flag
expansion as before. The 2D eigensolve's `hypot` is the `libm` crate's
(0.2.16, MIT OR Apache-2.0), a port of the musl code the C++ module linked,
so native and WebAssembly builds give the module's bits. The ellipsoidal
Čech builder still runs the C++ header.

- **No API change; same results, bit for bit.** The 110 cases recorded from
  the C++ builders through the API (`test/ellipsoid_oracle.test.mjs`: every
  centre, frame row, semi-axis and value as its bits, every refusal's class
  and message, the Cholesky `Error` at ratio 1e8 included) pass unchanged,
  and `rust/tda-core/tests/ellipsoid_fixtures.rs` checks the same file
  natively. The native differential against the C++ with musl's `hypot`
  (`benchmarks/rust_ellipsoid`): 100,000 pairs (every field of the fit and
  the solver) and 100,000 clouds (fits and complexes, 985 million
  simplices) identical, before and after the optimisation below; 25
  mutants, 18 caught, the 7 survivors argued in
  `benchmarks/rust_ellipsoid/RESULTS.md`. Timings not measured (the machine
  was never quiet).
- The kernels, the pair solver and the pair phase are specialised by
  dimension, and the k nearest neighbours come from a bounded heap: the
  same operations in the same order (the neighbours and their order are
  unique).
- `rust/tda-core` gains its first dependency, `libm`
  (`THIRD_PARTY_LICENSES.md`).

### Changed: the Rust engines' exp and pow are musl's on every target (2026-10-16)

The Rust engines take `exp` and `pow` (persistence image weight and
Gaussian, Wasserstein ground metric, diagonal factor, costs and final root,
the Rips grid size) from `rust/musl-math`, a port of Emscripten 4.0.15's musl
operation for operation, instead of Rust's `f64` methods. `musl-math` ports
`exp.c`, `pow.c` and `log.c` (Arm's optimized-routines, with their tables)
and `hypot.c` (MIT, see `THIRD_PARTY_LICENSES.md`); no engine calls its
`log` or `hypot` yet.

- **The shipped module is unchanged:** it linked musl's routines before; the
  suite's bit-exact fixtures pass as before.
- **The wasm-bindgen shadow now equals it:** `knownDifferences` in
  `test/bindgen-scope.json` is empty (the parity run compares 26,423 calls,
  all identical) and `test/representations_oracle.test.mjs` passes on the
  shadow alone.
- **Native builds** of `tda-core` and `ot-diagram` now give the same image
  pixels and distances as the module (they used the platform's libm).
- **Tests:** `rust/musl-math-oracle` holds musl's recorded results (edge
  cases and 5.2 million seeded cases, at least 10^6 per function) and
  checks the port bit for bit natively and on `wasm32-unknown-unknown`
  (`npm run test:musl-math`, a CI step); a guard test fails if the shipped
  Rust calls `exp`, `ln`, `log`, `powf`, `hypot`, `cbrt`, `exp2`, `log2` or
  `cosh` of `f64` again.
- `rust/ot-diagram/src/persistence.rs` now differs from ot-core's
  (`musl_math::pow` for `f64::powf`, recorded as "ahead" in
  `UPSTREAM.json`); ot-wasm has to take the same change for
  `scripts/sync-ot-diagram.mjs --compare` to pass again.
- No API change, so no migration row.
### Fixed: inputs beyond the range of the exact predicates are refused, not answered (2026-10-16)

The triangulations and the k-fold cover's exact signs are exact only while
no expansion product overflows or underflows. Release builds did not check
that, and some inputs got a wrong complex without an error. Now:

- `alphaComplex`, `delaunayCechComplex`, `cechPersistence` (dimensions 1–3)
  and the k-fold cover refuse, with a `RangeError` whose message says
  "input outside the range of the exact predicates" and why, input whose
  centring overflows (coordinates near the largest double: before, every
  site came out hidden and the complex was a set of vertices and edges).
- The triangulations check, on every call and in release builds, that no
  exact product can underflow after the scaling (a condition on the lowest
  set bits of the scaled coordinates per axis and of the heights; derived
  in `rust/tda-core/src/triangulation/mod.rs`). Through the public API the
  failing inputs (weights above about 2^992 times the squared extent) were
  already refused by the power-sphere overflow check; the Rust API returned
  another triangulation (for example from spacing 2^-195 under a weight of
  2^1022 on a 4^3 lattice).
- The k-fold cover checks once per call that its exact signs cannot
  underflow (the finest bit of the centred coordinates within 2^177 of the
  largest magnitude, for polynomials of degree 6) and that no centred
  coordinate reaches 2^1021. The bound is sufficient, not tight: a cloud
  with a coordinate like 2^-600 next to unit coordinates is refused. Its
  orientation test now scales the differences like the other exact signs
  (before, it overflowed from about 2^340 and underflowed near 2^-1000),
  and the scaling of differences no longer splits the scale factor (which
  overflowed for clouds below about 2^-970).
- The affine rank of the alpha and Delaunay–Čech input is decided on the
  centred coordinates scaled by a power of two: a 3D cloud at 2^600 was a
  line and at 2^-600 a single point. Where nothing overflowed or
  underflowed the decision is bit for bit the old one.

Every recorded fixture is unchanged. Tests: `test/exact_range.test.mjs` and,
in `rust/tda-core`, `heavy_weights_on_fine_lattices_are_exact_or_refused`,
`coordinates_and_weights_near_the_double_range_are_exact_or_refused` (3D
and 2D) and the range tests of `triangulation/exact.rs`.

### Changed: the k-fold cover complex is Rust end to end (2026-10-15)

`kFoldCoverComplex` and `kFoldCoverPersistence` no longer run C++: the module
calls `tda_kfold_cover` (`rust/tda-core-c/src/kfold.rs`), which makes the
entry points' checks and builds the complex with `tda_core::kfold`
(`rust/tda-core/src/kfold`) on the Rust triangulation and exact signs, then
the Rust explicit complex and reducer as before. `src/geom/kfold_cover.hpp`
moved to `test/native/kfold_cover.hpp` as the oracle of
`test/native/test_rust_kfold.cpp`.

- **Same results.** The port follows the C++ operation for operation, so the
  output is the same bit for bit: `test/kfold_port_oracle.test.mjs` holds 168
  cases recorded from the C++ builder before the port (complexes, mosaics,
  diagnostics, diagrams, 35 refusals with their class and text), all 168
  equal (6 cases added later from the same C++ build: inputs with exactly
  zero side signs, an exact zero beyond depth k in the exact fallback, and
  ties in the rank check), and the native differential `test/native/test_rust_kfold.cpp`
  compares the two builders bit for bit: at the size of the final code's
  full run, 9,064 builds (40.8 million simplices, 1,079 refusals, 297 through
  the exact fallback, 476,460 side signs decided exactly) with 0 differences.
- **Faster.** Separate commits, each checked by the same differential: hash
  lookups instead of bisection, table sorts on packed 128-bit keys, simplices
  emitted as packed keys, and the exact fallback's in-sphere minors computed
  once per quadruple. Timings were not measured (the machine was loaded);
  natively the Rust retires 0.49 to 0.63 of the C++'s instructions and spends
  0.39 to 0.62 of its cycles on general-position clouds, 0.33 and 0.39 on the
  exact fallback (`benchmarks/rust_kfold/RESULTS.md`).
- **One message.** With three or more copies of one position, the refusal
  ("points i and j are identical") names the two smallest indices of the
  lexicographically first repeated position. The C++ named two copies of that
  position, whichever its unstable `std::sort` put first: another pair on
  about half of such inputs (measured with libc++, native and Emscripten:
  10,154 of 20,000 random clouds of 7 to 409 points with 3 to 6 copies). The
  order of the checks and every other message are unchanged.
- `dist/tda.wasm`: 1,342,835 → 1,357,491 bytes (two local builds, one
  toolchain).

### Removed: the vendored Geogram PSM (2026-10-15)

`third_party/geogram_delaunay` (48,830 lines of C++, BSD-3) is deleted. The
module stopped compiling it with the entry below; the native test oracle that
still used it, the Geogram differential tests and the Geogram benchmark
harness go with it.

- **Its oracle outlives it as fixtures.** Before the deletion, Geogram's
  outputs were recorded on 1,300 triangulation inputs (900 3D inputs of the
  fuzz families through each entry point, 400 planar general-position ones)
  and about 280,000 signs of the k-fold cover's predicates;
  `rust/tda-core/tests/triangulation_geogram.rs` regenerates the inputs and
  requires the same digests (`cargo test`).
- **Licences.** No file under `third_party/` is vendored or shipped any more
  (`package.json` `files` and the release tarball lose Geogram's `LICENSE`).
  The regular triangulations follow Geogram's conventions, so
  `THIRD_PARTY_LICENSES.md` keeps both of its BSD-3 notices, under an entry
  that says what was ported and what was not.
- `test/native/lsan.supp` is gone: its one suppression was Geogram's logger.
- `benchmarks/cross_language/build.py` builds the native geometry driver
  against the Rust core's static library for trees without the PSM.
- The module is unchanged (1,342,835 bytes).

### Changed: the k-fold cover's exact signs are Rust; Geogram is not compiled (2026-10-15)

The k-fold cover's exact fallback and side tests called Geogram's predicates
(`PCK::orient_3d`, `PCK::side4_3d`, `PCK::in_sphere_3d_SOS`) and its
`expansion_nt` arithmetic. They now call the Rust core
(`rust/tda-core/src/triangulation`: `predicates::orient3d`, and in
`exact.rs` `side4_3d`, `side4_3d_sos`, `in_sphere_3d_sos`, `dot_diff_sign`,
`circumcentre_side_sign`), through the C ABI of `rust/tda-core-c`. With the
triangulations already in Rust, no code of the module uses Geogram, and
`scripts/build_ph.sh` no longer compiles it.

- **The same signs.** Exact signs do not depend on how the polynomial is
  evaluated; the perturbation is Geogram's 3D rule, priorities by index (its
  address order). The native differential against Geogram's code
  (`test/native/test_kfold_predicates_geogram.cpp`) compares 56,331
  orientations, 51,978 unperturbed in-sphere tests (1,152 of them exact zeros),
  51,978 perturbed ones (1,152 decided by the perturbation) and 56,331 of each
  side-test sign on random, lattice and rounded-sphere points: none differs.
  Every k-fold fixture is unchanged: the rhomboidtiling counts, the bundled
  sphere at k = 4 and 5 (the exact fallback), the live Python oracles and the
  k-fold cases of `test/triangulation_oracle.test.mjs`.
- **Wasm size:** `dist/tda.wasm` is 1,342,835 bytes (gzip -9 506,386), from
  1,699,463 (625,924) after the 2D change below: 356,628 bytes fewer, gzip -9
  119,538 fewer; and 314,418 fewer than main `ba12c998` (1,657,253, gzip -9
  608,339) before the three triangulation changes. Geogram's logger, command
  line and stream code went with it.
- The PSM stays in `third_party/geogram_delaunay` as a native test oracle
  only, until the next change removes it.

### Changed: the 2D regular triangulation is Rust, with a consistent tie rule (2026-10-15)

Planar input of the weighted alpha complex (rank 2, a coplanar 3D cloud
projected onto its plane) and of the Delaunay–Čech complex (2D and coplanar
input) is triangulated by the Rust core (`rust/tda-core/src/triangulation`,
`regular_triangulation_2d`) instead of the vendored Geogram PSM's "BPOW2d".
Geogram is left for the k-fold cover's exact predicates only.

- **Behaviour change on cocircular planar input.** Where four or more sites
  are cocircular after lifting, several triangulations are regular and the
  tie rule picks one. Geogram's 2D rule (`side3h_2d_exact_SOS`) is not a
  consistent perturbation: its terms for the first and the last site of a
  test do not belong to one perturbation of the heights (research report 01,
  §1.3.2), so its output followed the insertion order (30 calls of the
  alpha path gave 30 distinct triangulations of a 9x9 grid). The Rust rule
  lowers every height h_k by eps^(k+1) (k the site's priority, the 3D rule's
  convention) and returns the exact sign of each test on that one perturbed
  input; the proof is in `predicates2.rs`. The result is the regular
  triangulation of the perturbed sites, whatever the insertion order
  (`tests2.rs`: 30 random orders on grids up to 12x12, one triangulation;
  Geogram's rule plugged into the same code gives several).
- **How often the result differs from Geogram's.** Never in general position
  (40,000 of 40,000 random clouds agree, 13.3 million Geogram triangles,
  `benchmarks/triangulation/run.sh fuzz2d`; 800 of 800 in the native suite).
  On random cocircular lattice subsets: 60 of 20,000 on the Delaunay–Čech
  path (Geogram's order was fixed there, and only its term for the first site
  differs); on the alpha path, where Geogram's order was random, 7,524 of
  20,000 differ from one Geogram call.
- **Recorded fixtures.** None of the fixtures recorded before this change
  moved: the alpha oracle's `coplanar_grid_6x6` and lattice digests, the
  Delaunay–Čech lattice comparisons (E4) and the GUDHI counts (E5), and every
  planar case of `test/triangulation_oracle.test.mjs`. Thirteen cases were
  added to that oracle (recorded from the Geogram build first) where the two
  rules disagree: the eleven Geogram answered stably are re-recorded with the
  reason; each keeps its simplex counts, and its diagram is the recorded one
  bit for bit (the test checks this, T4). The other two, and the 9x9 grid,
  moved between calls under Geogram and are stable now.
- **Planar heavier copies.** The planar path keeps the heaviest of points at
  one position too (the 3D fix below); `test/repeated_positions.test.mjs`
  gains a coplanar case against GUDHI, which the Geogram build fails in 200
  of 200 calls.
- Flat (zero-area) triangles along collinear hull points stay as they were:
  10 on a 6x6 grid, 16 on 8x8, 21 on 9x9, 32 on 12x12, as with Geogram. They
  are flat in the input coordinates only: the wrapper centres and projects
  the points onto the plane it computes, which rounds them; on exact
  coordinates the triangulation produces none.
- Row added to `docs/MIGRATION-0.3.md` ("Results that changed after 0.3.0").
- **Wasm size:** `dist/tda.wasm` 1,699,463 bytes (gzip -9 625,924), from
  1,700,171 (624,764) after the 3D change below: 708 bytes fewer, gzip -9
  1,160 more. Geogram is still compiled for the k-fold predicates (its
  factory keeps both triangulation classes linked) until the next change.

### Fixed: `alphaComplex` keeps the heaviest of points at one position (2026-10-15)

Of several points at one position with different weights, the regular
triangulation uses the heaviest and hides the others; CGAL and GUDHI do. The
3D triangulation (Geogram's until the entry below) skipped any site it found
on an existing vertex whatever its weight, so the copy its randomized order
inserted first was the vertex: `alphaComplex` and `alphaPersistence` were
wrong on such input, not just irreproducible (research report 01, §1.3.1).

- **Now** every 3D path (weighted alpha, Delaunay–Čech, the k-fold level
  sweep) merges the sites at one position onto the one of largest weight,
  the smallest index on a tie, before triangulating; the others are hidden.
  Delaunay–Čech already kept the first of equal-weight copies (its weights
  are all 0), so it does not change; the k-fold cover refuses repeated
  input points, and a repeated level site sends it to its exact fallback as
  before.
- **Regression test** `test/repeated_positions.test.mjs` against GUDHI 3.12
  (`AlphaComplex(precision='exact')`, fixture written by
  `scripts/generate_repeated_positions_oracle.py`): five inputs with heavier
  and lighter copies, every simplex with its value (1e-9 relative) and the
  diagram. The Geogram build (c1dc2de7) fails all five, with a wrong vertex
  set in 155 to 200 of 200 calls each; the Rust build passes, one result per
  input in 200 calls. Equal-weight copies keep the smallest index (GUDHI
  keeps the last; both are regular triangulations).
- **Planar input** (rank 2) kept the first copy inserted until the 2D
  triangulation moved to Rust (the entry above).
- Changed results: only inputs with points at one position and different
  weights (row added to `docs/MIGRATION-0.3.md`, "Results that changed after
  0.3.0"). No recorded fixture changes: the oracle cases with such copies
  were recorded as unstable, and are now stable.

### Changed: the 3D regular triangulation is Rust (2026-10-15)

The weighted alpha complex (3D input), the Delaunay–Čech complex (3D input)
and the k-fold cover's level sweep triangulate with the Rust core's regular
triangulation (`rust/tda-core/src/triangulation`, called from
`src/geom/regular_triangulation.hpp` through `rust/tda-core-c`) instead of
the vendored Geogram PSM's "BPOW". Planar input (Geogram's "BPOW2d") and the
k-fold cover's exact predicates are still Geogram's.

- **The same output wherever Geogram's was a function of its input.** The
  wrapper's steps (centring, Geogram's BPOW lifting, merging, Morton order)
  moved into Rust operation for operation, and ties are broken by Geogram's
  Simulation of Simplicity rule, term for term. Evidence: 154 of the 158 cases
  of a new public-API oracle recorded from the Geogram build
  (`test/triangulation_oracle.test.mjs`) have the recorded complexes and
  diagrams bit for bit; the native differential against the old code path
  (`test/native/test_triangulation_geogram.cpp`, kept in
  `test/native/geogram_oracle.hpp`) agrees on all 986 comparisons, 569,931
  Geogram tetrahedra; the full-size fuzz (`benchmarks/triangulation`) on all
  180,000 inputs. The alpha oracle of 2026-10-04 and every other fixture are
  unchanged except as listed below.
- **Inputs at extreme scales are now triangulated correctly.** The predicates
  scale the sites by a power of two first, which keeps every sign exact.
  Geogram's exact arithmetic overflowed or underflowed beyond about 1e80 and
  1e-80: a 30-point cloud scaled by 1e80 lost 11 of its 30 points, and at
  1e150 there were no tetrahedra and the builders refused the input with
  "full-rank input produced no tetrahedra (unexpected)". Eight recorded
  results change, each re-recorded with its reason and its old entry
  (`before`): `extreme_scale_triangulation_fails` in the alpha oracle and in
  the flat API oracle, and six cases of the new oracle (alpha at 1e±80 and
  1e±150, Delaunay–Čech at 1e±80). The native F17 test (`test_alpha_fast.cpp`) lost that input, which
  no longer fails.
- **Repeated points in 3D are resolved by a fixed rule** on every path, so the
  weighted alpha complex is reproducible on them (the smallest index in this
  change; the heaviest copy since the fix above); Geogram kept the copy its
  randomized insertion order inserted first.
- **Point location cannot run away.** An inexact walk with a step budget, then
  an exact walk capped at the number of cells, then a scan of every cell
  (Geogram's inexact walk decremented its budget past zero).
- **Wasm size:** `dist/tda.wasm` 1,700,171 bytes (gzip -9 624,764), from
  1,657,253 (608,339) on main `ba12c998`: 42,918 bytes more. Geogram is
  still compiled for the planar path and the k-fold predicates (and its
  factory keeps the 3D class linked), so the Rust triangulation adds to it
  until the later steps remove Geogram.

### Changed: the box filtration runs in the Rust core (2026-10-15)

`boxFiltration` and `boxFiltrationPersistence` build the boxes, the edge
births and the complex in `rust/tda-core/src/boxes.rs`, a port of the C++
builder, operation for operation (no fused multiply-add, the same sums in
the same order, C++ `std::max`/`std::min` semantics, ties in the descent to
the lowest subset). The C++ header moved to `test/native/box_filtration.hpp`
as the test oracle and is no longer compiled into the module. Only the
embind binding stays C++.

- **No API change; same results, bit for bit.** The 78 cases recorded from
  the C++ builder through the API (`test/box_oracle.test.mjs`: every field,
  every box of every step, every value as its bits, every refusal's class and
  message) pass unchanged, and `rust/tda-core/tests/box_fixtures.rs` checks
  the same file natively. The native differential against the C++
  (`benchmarks/rust_box`): 100,000 random and degenerate cases and 31 edge
  cases identical, 1.25 billion simplices; 24 mutants, 14 caught, the 10
  survivors argued in `benchmarks/rust_box/RESULTS.md`. Timings not
  measured (the machine was never quiet).
- One difference that no recorded input reaches: when the buffer of every
  box at every step (up to 2^28 − 1 doubles) cannot be allocated, the C++
  threw `std::bad_alloc`; the Rust builder returns an `Error` saying the
  boxes do not fit in memory (migration row). With `boxes: true` the builder's
  numbers are appended to that buffer in place, so the extents are held once,
  as in the C++, and a failure there is the same `Error`, not a trap.

### Fixed: the box filtration refuses step counts it cannot hold (2026-10-15)

`boxFiltration` and `boxFiltrationPersistence` with a `stepSize` so small
against the cloud's extent that the paper's step count m (the extent over
`stepSize`, floored, plus one) passes 2^31 − 1 returned `numSteps: -2147483648`
and a complex without edges, and ignored `maxSteps`; a count just below it
wrapped the size of the boxes' buffer and failed with the C++ library's
message "vector". Now (`src/geom/box_filtration.hpp`):

- `maxSteps` applies first: m = 10^10 + 1 with `maxSteps: 3` builds 3 steps.
- An uncapped m past 2^31 − 1 is a `RangeError`, "box_filtration: step size
  too small for this point cloud" (the message the engine already gave when
  the extent over `stepSize` overflowed).
- Boxes of all steps past 2^28 − 1 doubles (2 GiB; (m + 1) · n · 2d of them)
  are an `Error`, "box_filtration: the boxes of N points at S steps exceed
  2^28 − 1 doubles; raise the step size or cap the steps", before anything is
  allocated.

Every other input gives the same results as before, bit for bit
(`test/box_oracle.test.mjs`: the 73 cases recorded before the change pass
unchanged; 5 cases of these inputs added). Migration row in
`docs/MIGRATION-0.3.md`.

### Added: a wasm-bindgen shadow of the module, tested in CI, not shipped (2026-10-15)

`rust/tda-wasm` binds the 26 Embind entry points that are Rust end to end
(`cechPipeline` for points in dimension 4 and above) with wasm-bindgen (`wasm32-unknown-unknown`, no Emscripten), under the same
names, arguments, results and messages. `npm run build:bindgen` builds it
into `dist-bindgen/` and `dist-parity/`; `npm run test:bindgen` runs the
whole suite with every bound call compared against the shipped module, and
the files of `test/bindgen-scope.json` on the shadow alone (CI job
`bindgen-shadow`, Node 22 and 24). The package is unchanged. The two known
differences it started with (`persistenceImage` pixels up to 3 ulps,
`diagramWasserstein` at a non-integer order 1 ulp, from Rust's libm against
Emscripten's musl) are gone since the engines call `musl-math` (next
entry).

`bindgen-shadow`, Node 22 and 24). The package is unchanged. Known
differences: `persistenceImage` pixels (up to 3 ulps) and
`diagramWasserstein` distances at a non-integer order (1 ulp), from Rust's
libm against Emscripten's musl (`rust/tda-wasm/README.md`).
### Changed: the coupled alpha complex is built in Rust (2026-10-15)

`coupledAlphaComplex` now runs `rust/tda-core/src/coupled_alpha`, a port of
the C++ builder `src/geom/coupled_alpha_2d.hpp`. Its output is unchanged, bit
for bit: the C++ computed in `long double`, which is IEEE binary128 in the
module, and the port computes the same operations in the same order in a
software binary128 (`binary128.rs`; Rust has no stable `f128`).

- **Same results:** 84 calls recorded through the API of the C++ build
  (`rust/tda-core/tests/fixtures/coupled_alpha/cases.txt`, checked natively
  by `rust/tda-core/tests/coupled_alpha.rs` and through the module by
  `test/coupled_alpha_fixtures.test.mjs`), and, outside CI, 200,161 point sets
  (11.5 million simplices) and 22,000,000 binary128 operand pairs against the
  C++ compiled with Emscripten (`test/native/coupled_alpha_oracle`). Same
  refusals and messages.
- **Size:** `dist/tda.wasm` 1,627,843 bytes against 1,623,575 for main at
  `ab2fdddf` (+4,268 bytes, +0.26%; +2,312 bytes gzip -9).
- **No API change**, so no migration row.
- The C++ header moved to `test/native/coupled_alpha_2d.hpp`, where
  `test_coupled_alpha.cpp` keeps its independent oracles and the differential
  driver runs it.

### Changed: estimated wing normals choose tied neighbours by index (2026-10-15)

With a neighbour count (`normals: k`), `wings`, `wingComplex` and
`wingPersistence` estimate each normal from the k nearest neighbours. Those
are now the k smallest (squared distance, index) pairs, in that order: among
neighbours at the same distance the lower indices win, and the sums of the
circle fit and of the PCA fallback run in that order. Until now
`std::nth_element` on the distance alone chose among ties and left the k
neighbours in an order the C++ standard leaves to the library
(`src/geom/wing_complex.hpp`, `estimate_wing_normal_fits`). The change makes
the estimate a function of the input alone, which the Rust port of the
builder (rust-port-2026-10, report 03) needs to reproduce it bit for bit.

- **User-visible on clouds with tied neighbour distances.** Measured through
  the public API against main `c1dc2de7` on 3,000 seeded clouds
  (`benchmarks/wing_neighbours/compare.mjs`, seed 1; 6 to 40 points, k from
  2 to 12): on points of the integer grid {0..5}^2, 963 of 1,000 clouds get
  different wings and 834 have at least one normal turned (largest change of
  a component 2, a flip); on uniform random points and on evenly spaced
  circle samples no normal turns, but the last bits move in 903 and 935 of
  1,000 clouds (largest component change 1.7e-14 and 1.3e-15), through the
  order of the sums. The complexes of `wingComplex` (q 0.3, θ π/3) differ in
  871, 905 and 921 of the 1,000 clouds of each kind. Supplied normals
  (`normals` as an array) are unchanged.
- **Pinned.** `estimated_normals_break_distance_ties_by_lowest_index`
  (`test/native/test_wing.cpp`) and the matching `wings` test
  (`test/wing.test.mjs`): on the 3 x 3 grid with k = 2 the centre and the
  point (1, 2) now get the normal (1, 1)/√2; libc++'s partition gave
  (1, −1)/√2 and (−1, 1)/√2.
- **Re-recorded.** The oracle entries of the wing complexes with estimated
  normals that moved (`wing_circle` in `test/fixtures/engine_routing` and
  `test/fixtures/flat_api`; `wing_circle_k6` and `wing_dogbone_k5` in
  `test/fixtures/no_gudhi`) are recomputed from the 0.3 API by
  `benchmarks/wing_neighbours/rerecord.mjs` (their 0.2 recorders cannot run
  any more), with the oracles' digest functions; each carries a `rerecorded`
  note. Same simplex counts per dimension and pair counts per dimension as
  recorded; the value bits moved. Every entry with supplied normals, and
  `wing_dim0`, is unchanged.
- **Migration.** A row in `docs/MIGRATION-0.3.md` ("Behaviour changes after
  0.3.0"). To keep a 0.3.0 result, pass its normals back in as an array
  (`wings(...).flatMap((w) => w.normal)` from 0.3.0).


### Changed: the full Čech and witness complexes are Rust (2026-10-15)

The enclosing ball (any dimension), the full Čech complex and its value rule,
the kd-tree, farthest-point sampling, the relaxed weak witness complex and the
3D power sphere moved from C++ (`src/geom`) to the Rust core
(`rust/tda-core/src/geometry`), ported operation for operation.
`cechComplex`, `cechPersistence` for points in dimension 4 and above and
`witnessComplex` are now Rust end to end, checks included; the C++ weighted
alpha and k-fold builders call the Rust power sphere, and the C++
Delaunay–Čech builder the Rust value rule (`src/geom/rust_geometry.hpp`). The
six C++ headers are no longer in the module; they live on in `test/native` as
the native tests' oracle.

- **Same output, bit for bit.** `test/cech_witness.test.mjs` compares 159
  results recorded through the public API from a build of main at c1dc2de7
  (before the port): `cechComplex` in dimensions 1 to 8 with every value bit
  (near-overflow clouds where a ball from scratch is NaN included),
  `cechPersistence`, `delaunayCechComplex`, alpha and k-fold persistence,
  `witnessComplex` in dimensions 1 to 8 including the kd-tree path, and 31
  refusals of the module's entry points with their classes and messages. All
  equal. `test/native/test_rust_geometry.cpp` compares the Rust with the C++
  it replaced, natively and on the bits (enclosing balls, degenerate supports,
  whole Čech complexes, the value rule with competing facet balls, power
  spheres, farthest-point sampling, kd-tree queries, whole witness complexes,
  the Delaunay–Čech values); counts at scale in
  `research/rust-port-2026-10/07-port-cech-witness.md` of the TopoLab
  workspace.
- **Size limit while building.** The full Čech and witness complexes are now
  refused while they are built once they pass 2^25 simplices (the explicit
  complex's limit): `input too large: the Čech complex would have more than
  33554432 simplices (33554433 or more); …` (`the witness complex` for the
  witness complex), an `Error`. Before, the C++ builders had no limit: such a
  complex was built in full and then refused by the explicit complex
  (`input too large: the complex would have more than …`), or the module ran
  out of memory first. Below the limit nothing changes.
- **Errors are unchanged**: the same texts in the same order of checks
  (`Dimension must be positive, got …`, `Need at least 2 points for Čech
  complex, got …`, `cech_complex: max_radius must be positive`,
  `num_landmarks must be at least 1, got …`, `max_alpha_square must be
  non-negative, got -0.500000` with C's `%f`, …), as `RangeError`.
- **Reusable pieces** for the ellipsoidal Čech port: `geometry::nerve` (clique
  expansion of a pairwise graph with a per-candidate certificate, witness
  inheritance, all-facet monotonicity repair with a repair count, a simplex
  budget) and `geometry::kdtree` (exact k nearest and range queries, ties by
  index, any dimension).
- `dist/tda.wasm` grows by 30,981 bytes against main ab2fdddf (1,623,575 to
  1,654,556; gzip -9 +9,547, brotli -q 11 +7,874): the enclosing ball has a
  stack-array form for dimensions 1 to 4 (the C++ had one for 1 to 3), and
  the nerve enumerator and the witness builder are generic Rust. Speed: not
  measured (the machine's load average stayed above 6, the rule for
  timings).
- `THIRD_PARTY_LICENSES.md`: GUDHI's notice now applies to
  `rust/tda-core/src/geometry/sampling.rs`, the Rust port of the edited
  `choose_n_farthest_points`; the file carries the notice.

### Changed: Mapper runs in the Rust core, and needs `load()` (2026-10-15)

`mapper` (`@topolab/tda-wasm/mapper`) computes the lens range, the interval
cover, the pull-back, the `threshold_components` clustering and the nerve in
`rust/tda-core/src/mapper`, one call into the package's module. The
TypeScript in `src/mapper/` checks the options, copies the lens values and
writes the `topolab.mapper.v1` record.

- **API change: `./mapper` needs the module.** Call `await load()` first;
  `load` is now exported from `@topolab/tda-wasm/mapper` too (it is the
  root's, the same module). Before it, `mapper` throws
  `Error('@topolab/tda-wasm is not loaded: await load() first')`, before
  looking at its arguments. Migration row in `docs/MIGRATION-0.3.md`.
- **Records unchanged, bit for bit**, provenance included (`engine` stays
  `"@topolab/tda-wasm"`, the package; no provenance field names the
  implementation language, so none had to change). Evidence: an oracle
  recorded from the TypeScript before the port (`test/mapper_oracle.test.mjs`:
  152 records of clouds of 2 to 20,000 points, 38 refusals; every number
  compared as IEEE bits) and a differential against the old pipeline, kept as
  a test oracle in `test/fixtures/mapper_rust/reference.mjs`
  (`test/mapper_differential.test.mjs`: 3,000 random inputs per run; 50,000
  once, 49,742 records and 258 constant lenses, all equal).
- **New refusal:** a cover of more than 2^32 − 1 intervals is an `Error`
  ("input too large: …") instead of a failed allocation.
- The clustering still tests every pair of a pull-back (O(m^2)); no
  neighbour search was added.
- The stage tests (`test/mapper_cover.test.mjs`, `test/mapper_nerve.test.mjs`)
  now observe the stages through `mapper` (the internal `buildIntervalCover`,
  `pullBack`, `lensRange`, `thresholdComponents`, `buildNerve` and
  `squaredDistance` are gone).

### Changed: the `minPersistence` filter runs in the Rust core (2026-10-15)

The filter every diagram function applies at `minPersistence` (keep a finite
pair when `death - birth > minPersistence`, an essential one always) moved
from the TypeScript wrapper (`isLong`, `longPairs`, `keepRows`,
`keepEntries`) to `rust/tda-core/src/min_persistence.rs`: diagrams call it
through the module (`longPairsFlat`), and `ripsPersistence` with
`representatives` drops the pairs and their representatives in the engine.
Same results: an oracle recorded before the change
(`test/min_persistence_oracle.test.mjs`: 36 cases, 180 calls, every output
array byte for byte) passes. No API change.

### Changed: volume-optimal cycles run in the Rust core (2026-10-15)

`volumeOptimalCycles` runs `rust/tda-core/src/voc`, a port of the C++
merge-tree engine (`src/geom/volume_optimal_cycle.hpp`, now
`test/native/volume_optimal_cycle.hpp`, kept as a test oracle and not built
into the module). The results are the same, byte for byte: every pair, value
bit, volume and boundary simplex and cycle vertex, in the same order, and
every refusal with the same class and message.

- **No API change.** Same function, options, fields and messages.
  `minPersistence` is now applied by the engine instead of the wrapper (the
  same test, `death - birth > minPersistence`, so the same results), and the
  CSR shape of the complex is checked by the engine with the messages the
  C++ binding had.
- **Evidence.** An oracle recorded through the API from the C++ engine
  before the port (`test/volume_optimal_oracle.test.mjs`: 270 complexes,
  3,988 calls, 355,193 results, 24 refusals; every output array compared byte
  for byte); a native differential (`benchmarks/rust_voc/`: 10,000 random
  alpha filtrations, 1,234 tie-heavy complexes and 13 refusals, 0
  differences, also against the older frozen engine); unit tests in
  `rust/tda-core/src/voc/tests.rs`; a mutation run (see
  `benchmarks/rust_voc/RESULTS.md`).
- **Speed:** see `benchmarks/rust_voc/RESULTS.md`; no claim is made without
  a measurement on a quiet machine.
- **Internal:** the module's `volumeOptimalCycleFlat` and
  `volumeOptimalCyclesFlat` became one `volumeOptimalCyclesFlat` that
  returns one `Float64Array`; `src/persistent_cohomology.cpp` lost its VOC
  marshalling.

### Changed: equal volume-optimal cycles keep the merge-tree order (2026-10-15)

`volumeOptimalCycles` sorts its results by (birth, death) with a stable sort
(`std::stable_sort`; it was `std::sort`). Results with equal (birth, death)
now come in the order the merge tree created them: the filtration walked from
its end, so in reverse order of their birth faces. Before, their order was
whatever libc++'s introsort gave, which differs from that once there are more
than about 30 results, and with `pair`, a query matching several equal results
took the first in that order.

- **What moves:** only the order of results with exactly equal birth and
  death, and with `pair`, which of those equal results is answered. No pair,
  volume or boundary changes. Inputs without such ties (random alpha
  complexes) are unaffected: in the Rust spike of report 04, 0 of 10,000
  random alpha filtrations and 185 of 1,195 tie-heavy grid triangulations
  changed order.
- **Re-pinned:** the frozen C++ reference (`test/native/volume_optimal_reference.hpp`)
  sorts the same way, and two entries of `test/fixtures/witness_voc/oracle.json`
  (`grid_triangulation_ties` and its shuffle) have a new order digest; their
  results as a set and every single-pair answer are the recorded ones
  (`test/fixtures/witness_voc/repin_stable_sort.mjs` checks both before it
  writes).
- **Pinned:** 80 triangle cavities with two shared pairs, natively
  (`test_volume_optimal.cpp`) and through the API (`volume_optimal.test.mjs`);
  both fail with `std::sort`.

This makes the order a contract the Rust port of the engine can match bit for
bit.

### Added (experimental): `prepareComplex` in `@topolab/tda-wasm/experimental` (2026-10-15)

A new entry point, `@topolab/tda-wasm/experimental`, for APIs that may change
or go away in any release. Its one function, `prepareComplex(complex)`, makes
the checks of `persistence`, copies the complex into the module's memory and
orders it with its facets once; the returned `PreparedComplex` answers
`persistence({ coeff, minPersistence })` with the same arrays, in the same
order, as `persistence(complex, opts)`, running only the reduction.

- **The handle owns native memory.** It is a snapshot (later changes to the
  input arrays do not reach it), local to its thread's module and not
  transferable; its diagrams are plain copies. `dispose()` is idempotent and
  `unload()` disposes every outstanding handle; a handle never disposed lives
  until `unload()`.
- **The root entry point is unchanged**: same exports, same behaviour, no
  state. `prepareComplex` is not exported from it.
- **Measured** by Codex on 2026-10-14 (one quiet Apple M2 Ultra, Node 24.4.0,
  11 alternating rounds; `benchmarks/prepared.mjs`): a reused query 3.8x
  (219 cells) and 4.3x (59,660 cells) faster than `persistence`; with
  preparation and disposal included, two queries 1.5x and 1.6x, five 2.4x and
  2.6x. A single query gains nothing. Details in
  `docs/PREPARED-COMPLEX-INVESTIGATION.md`.
- Tests (`test/prepared.test.mjs`): equality with `persistence` over five
  fields and three cutoffs, input mutation, identical refusals, native owner
  counts after disposal and `unload()`, a Node worker, and a run with
  JavaScript string code generation disabled (the CSP case). A browser page,
  `examples/web/prepared.html`, loads the entry point under a
  `script-src 'self' 'wasm-unsafe-eval'` policy (`cypress/e2e/demos.cy.js`).

### Changed: landscapes, images and Betti curves run in the Rust core (2026-10-15)

`persistenceLandscape`, `persistenceImage`, `bettiNumbers` and `bettiCurve`
are now computed by `rust/tda-core/src/representations`, reached through
three C ABI calls (`tda_landscape`, `tda_image`, `tda_betti_curves`); the
C++ glue only copies one array in and one out, and the TypeScript wrappers
only check arguments and cut the result into the API's arrays.

- **Same results, bit for bit.** 535 calls and 82 refusals recorded from
  main at 0657e6e6 through the public API replay unchanged
  (`test/representations_oracle.test.mjs`); 100,000 random calls of each
  function against that build in WebAssembly and 200,000 landscapes and
  200,000 images natively against the C++ show no differing bit, count or
  message (`benchmarks/rust_representations`). The image adds each pixel's
  terms in the C++'s order, with the same `exp` and `pow`.
- **Removed from the module:** the landscape kernel `src/geom/landscape.hpp`
  and the image loop of `persistenceImageFlat` (now the native oracle
  `test/native/representations_reference.hpp`, with `test_landscape.cpp`),
  and the TypeScript Betti code of `src/diagram.ts`.
- **`bettiNumbers` and `bettiCurve` need `load()`** (they were pure
  TypeScript); before it they throw the not-loaded `Error` like every other
  function of the module. Arguments are checked as before, with the same
  messages.
- One landscape call computes every level from 1 to `layers` in one pass
  (it called the module once per level). The bounds `'auto'` of an image
  are computed by the Rust core with the former TypeScript arithmetic.
- The module's internal exports changed shape: `persistenceLandscapeFlat`
  takes a level range, `persistenceImageFlat` an `auto` flag and returns the
  bounds before the pixels, `bettiCurveFlat` and `bettiNumbersFlat` take a
  packed diagram.

### Release preparation (2026-10-13)

- Build Embind invokers ahead of time with dynamic JavaScript execution disabled,
  so browser workers load under a CSP allowing WASM but refusing eval. A real
  module regression runs with Node string code generation disabled.

- Guard diagram Wasserstein's dense cost matrix at 16,777,216 entries before
  allocation; accepted results retain their exact-distance contract.
- Prepare reviewed npm archives and exercise installed-package/worker imports
  locally, without changing repository visibility or publishing anything.


### Fixed: every builder returns a non-decreasing filtration (2026-10-13)

The full Čech builder could emit a face a few ulps above its coface when the
input's ties are not exact in double precision (a triangle and its longest
edge can share one smallest enclosing ball, whose radius rounds differently
computed from different point subsets), and the strict `persistence` then
refused the builder's own complex — the failure webmcp-tda worked around by
lowering faces itself. A kept simplex is now raised to the largest value of
its faces (GUDHI's `make_filtration_non_decreasing` semantics; a face is
never lowered), so every builder's output is a filtration `persistence`
accepts.

- **Only the full Čech complex moved.** A property test over random and
  symmetric inputs (lattices, regular polygons, cube and FCC vertices,
  duplicated distances; `test/monotone_filtration.test.mjs`) finds every
  other builder already exactly monotone: Rips, Delaunay–Čech, alpha
  (weighted and unweighted), k-fold cover, witness, ellipsoid Rips,
  ellipsoid Čech, wing, box, coupled alpha 2D and cubical.
- **Values move by at most a few ulps, upward only.** Measured against the
  previous build over the symmetric corpus: 380 values change, all at former
  inversion sites, by at most 7 ulps (the 9x9 lattice rotated 30 degrees);
  the simplex sets are unchanged, and so are the persistence diagrams (the
  classes between a face and its coface are shorter than one ulp and drop
  out). The three no-GUDHI oracle entries that recorded the old values and
  the two-call refusal (`cech_grid_9x9_h01`, `cech_4d_grid9_rotated`,
  `cech_4d_grid7_diagonal`) are re-recorded on the fixed build; their
  recorded `cechPersistence` diagrams are unchanged, bit for bit.
- **The engine stays strict.** `persistence` still refuses a non-monotone
  complex a caller supplies, with the same message; the builders' internal
  lowering pass is now a guard that no longer fires.
- **Tests.** `test/monotone_filtration.test.mjs`: the webmcp-tda reproducer
  (the figure-eight cloud, the triangle [0, 1, 20] one ulp below its face
  [1, 20]) and the property test over every builder, asserting
  value(face) <= value(simplex) for every face and that `persistence` (for
  cubical, `cubicalPersistence`) accepts the output as built.

### Added: `minPersistence`, GUDHI's `min_persistence` (2026-10-12)

Values are computed in double precision, so on symmetric input (crystal
lattices, regular grids, images with tied values) lengths equal in exact
geometry differ by an ulp and the diagram holds bars about `1e-16` long. The
new option `minPersistence` leaves out every finite pair with `death − birth
<= minPersistence`; essential pairs are always kept.

- **Where.** Every function that returns a diagram: `persistence`,
  `ripsPersistence` (points and distance matrices), `cubicalPersistence`,
  `zigzagPersistence` (new second argument `opts`, type
  `ZigzagPersistenceOptions`) and every builder's `…Persistence`
  (`alphaPersistence`, `cechPersistence`, `kFoldCoverPersistence`,
  `ellipsoidRipsPersistence`, `ellipsoidCechPersistence`, `wingPersistence`,
  `boxFiltrationPersistence`, through `BuilderPersistenceOptions`), and
  `volumeOptimalCycles` without `pair`.
- **Default 0: nothing changes.** At 0 the engines' pairs are returned as
  before (the pairs of length zero were already left out); every fixture is
  unchanged.
- **Aligned.** Rips representatives (cycles and cocycles) and volume-optimal
  cycles lose exactly the entries of the pairs left out; `pairIndex` is
  renumbered against the pairs kept.
- **Zigzag.** With values the bars of `pairs` are measured on the values and
  `indexPairs` keeps every bar; without values the bars of `indexPairs` are
  measured in operations (every bar is at least one long).
- **Checked.** A finite number `>= 0`, else a `RangeError` naming
  `minPersistence`; a non-number is a `TypeError`.
- **One place.** The filter is in TypeScript, `src/diagram_of.ts` (`isLong`,
  `longPairs`), applied to the engines' flat pairs before they are split by
  dimension; `dist/tda.wasm` is unchanged.
- **Example.** Rips of a 4 × 4 triangular lattice (`maxDim: 1`): 3 H1 bars of
  length 1.1e-16 by default, none with `minPersistence: 1e-12`; a 2 × 2 × 2
  FCC crystal of 32 points (`maxDim: 2`): 12 H1 bars of length 5.6e-17 by
  default, none at `1e-12`, the 32 H0 and 4 H2 bars kept.
  `test/min_persistence.test.mjs`.

### Changed: zigzag persistence by the Rust zigzag engine (2026-10-12)

`zigzagPersistence` runs `tda_core::zigzag` (`rust/tda-core/src/zigzag.rs`),
a port of the C++ engine (the FastZigzag conversion of
`src/geom/zigzag_fast.hpp` and the record reading and value checks of
`zigzagPersistenceFlat`), whose cone filtration `tda_core::persistence`
reduces: the same bars, in the same order, with the same values and error
texts.

- **Left the module.** The C++ zigzag engine and the C++ reducer
  (`src/geom/twist_persistence.hpp`) are no longer compiled into
  `dist/tda.wasm`. Both stay in `test/native` (`zigzag_fast.hpp`,
  `twist_persistence.hpp`) for one release as the native tests' oracles.
- **Pinned.** Fixtures recorded from the C++ engine through the 0.3 API
  (`rust/tda-core/tests/fixtures/zigzag`), every `npm test` oracle
  unchanged, and a differential run of 82,000 calls (valid zigzags with
  random and with consecutive cell ids, their mutations and arbitrary
  records, with and without values) against the baseline module of main
  `333ecb76`: identical pairs, order, value bits and error texts
  (`benchmarks/rust_zigzag/`). Natively the C++ prints a negative NaN in an
  error text as `nan` (Darwin's libc), where the module always printed
  `-nan`; the Rust prints `-nan`.
- **Cell ids.** The engine looks up the cells in the complex in a table
  indexed by the id when the ids span at most about four times as many
  values as there are operations, and in a hash map otherwise.
- **Faster.** On the 19 filtrations of `benchmarks/benchmark_zigzag.mjs`
  (1,759 to 589,528 operations), with and without values, medians of 9
  interleaved runs on an Apple M2 Ultra shared with other work (load
  average 23 to 16): natively 0.53 to 0.91 of the C++'s time, 0.46 to 0.80
  for the module's export and 0.55 to 0.85 through `zigzagPersistence`.
- **Size.** `dist/tda.wasm` is 1,591,627 bytes (gzip -9: 584,408; brotli
  -q 11: 439,223), 25,159 fewer than the build with the Rust reducer below
  (gzip -9: −5,003; brotli -q 11: −2,220).
- The commutative-ladder module keeps its own zigzag port
  (`ladder/tda-ladder/src/zigzag.rs`, GF(p), oriented boundaries); its code
  and results are unchanged (`docs/LADDER.md`).

### Benchmarks: the zigzag rows of the 0.3 size sweep on the Rust engine (2026-10-12)

`benchmarks/python_comparison`: the zigzag series (`zigzagPersistence` with
values and on operation indices, 15 to 400 points) re-measured on `main` at
859c62bb and merged into `results/sweep-2026-10-11.json`
(`run_bench.py --merge-into`); SWEEP.md regenerated, naming build 859c62bb
for the zigzag tables and 333ecb76 for every other. Against Dionysus 2:
×2.37 to ×435 with values, ×2.76 to ×455 on indices (×2.21 to ×327 and
×2.88 to ×335 on the C++ engine); ours took 0.65 to 1.03 times as long as
on the C++ engine. Still faster in all 414 comparisons. Load (1 min) while
the zigzag groups ran: 4.1 to 5.4.

### Benchmarks: the size sweep against Python on 0.3 (2026-10-11)

`benchmarks/python_comparison`: the size sweep re-run on `main` at 333ecb76
through the 0.3 API, with the same inputs and protocol
(`results/sweep-2026-10-11.json`; SWEEP.md, with the 0.2 run's ratios
beside it). Ours is faster in all 414 like-for-like comparisons, none
within 10%; the smallest ratio is `bettiNumbers` on 219 simplices (×1.14).
`run_bench.py --merge-into` re-measures a subset (one engine's series) into
an earlier sweep, and every group records the engine build it ran on.

### Changed: persistence by the Rust reducer (2026-10-11)

`persistence`, every builder's `…Persistence` function, `cubicalPersistence`
of grids of 1 or 4 to 16 axes and the module's internal `getPersistentPairs`
reduce with `tda_core::persistence` (`rust/tda-core/src/persistence`), a
port of the C++ reducer `src/geom/twist_persistence.hpp`: the same pairs, in
the same order, with the same error texts, over every prime field up to
2^31 − 1.

- **Wiring.** Four C ABI functions of `rust/tda-core-c`:
  `tda_complex_persistence` (a complex the Rust core built; with the birth
  and death simplices for `getPersistentPairs`), `tda_cubical_persistence`
  (the core's cubical cells), `tda_ranked_persistence` (the weighted alpha
  and Delaunay–Čech arrays of `alphaPersistence` and `cechPersistence` in
  dimensions 1 to 3, read in place) and `tda_validate_coefficient_field`.
  An invalid input's message reaches JavaScript as the C++ reducer wrote it
  (the error's payload, without the "invalid input: " prefix), a
  `RangeError` as before; the checks come in the same order. Zigzag still
  reduces its cone filtrations with the C++ reducer, which also stays the
  native tests' reducer (`test/native`) for one release.
- **Pinned.** 180 diagrams recorded from the C++ reducer through the 0.3
  API (30 complexes over fields 2, 3, 5, 7, 46337 and 2^31 − 1, in
  `rust/tda-core/tests/fixtures/persistence`; checked against GUDHI up to
  46337 and against an exact Python reduction at 2^31 − 1, development-time
  oracles), reproduced bit for bit by homology, cohomology and the auto
  pick; random complexes against a brute-force reduction; every `npm test`
  oracle unchanged (2,001 passed on Node 24); differential runs against the
  C++ reducer on 212,199 random complexes, valid and malformed, with
  identical output.
- **Two checks the C++ does not make,** on views that are not the core's
  own (the Rust API's `FlatComplex`, the alpha and Delaunay–Čech arrays): a
  facet of the wrong dimension (the C++ reads a stale pivot entry, out of
  range) and a facet listed twice (the C++ can loop forever). The core's
  complexes and cubical cells are trusted views (`FilteredCells::is_trusted`)
  and skip them.
- **Faster.** Natively (Apple M2 Ultra, medians of interleaved runs) 0.67
  to 0.95 of the C++ reducer's time on a Rips 2-skeleton of 200 points and
  an alpha complex of 10,000 points, by every path, over Z/2, Z/3 and
  Z/(2^31 − 1). In the module, against the C++ path: `persistence` of Rips,
  alpha, Delaunay–Čech, Čech and explicit complexes 0.28 to 0.95 (a
  triangulated torus of 540,000 simplices over Z/3: 1,903 ms to 525 ms),
  `alphaPersistence` and `cechPersistence` 0.91 to 0.98, `cubicalPersistence`
  of 1 and 4 axes 0.55 to 0.98, tiny inputs 0.95 to 1.00. The field's table
  of inverses (primes below 2^16) is filled by the C++'s recurrence, one
  product an entry: setting up Z/46337 took 2.2 to 3.9 ms, now 0.10 ms (the
  Rips engine shares the field code).
- **Size.** `dist/tda.wasm` is 1,616,786 bytes (gzip -9: 589,411; brotli
  -q 11: 441,443), 25,385 more than 0.3.0's 1,591,401: the Rust reducer is
  added while the C++ one stays for zigzag.
- **Fixed.** `field.rs`'s test of the largest fields overflowed in a debug
  build (`cargo test` without `--release`); its random elements now come
  from a wrapping multiplication, the same elements a release build drew.

### Changed: `@topolab/tda-wasm` 0.3.0, the approved public API (2026-10-10)

The API of the 2026-10 review (rows s1–s5, g1–g14, u1–u4, t01–t26, l1–l4,
m1–m2, p1–p5, approved 2026-10-10), with no aliases or deprecated names: every
0.2 call has a row in [docs/MIGRATION-0.3.md](docs/MIGRATION-0.3.md) (old
call, new call).

- **Package.** `@topolab/tda-wasm` 0.3.0, `"private": true` until the first
  publish. Entry points `.`, `./mapper`, `./ladder`, `./tda.wasm`,
  `./ladder.wasm` and `./package.json`; `./persistent_cohomology`,
  `./persistent_cohomology_types`, `./types` and `./dist/*` are gone, and
  every built file but the two binaries is private. The module is built as
  `dist/tda.{mjs,wasm}` (was `dist/persistent_cohomology.*`).
  `test/exports.test.mjs` pins the exports of each entry point and the
  README's list of them.
- **Module.** `load(source?)`, `unload()`, `isLoaded()`, `version()`, then
  plain functions (`ot-wasm`'s lifecycle: a load in progress is shared, a
  failed one is dropped and can be retried, `unload()` overtakes a load in
  flight). `load()` reads `tda.wasm` from the file in Node and by `fetch`
  in a browser, or takes a URL, bytes, a `Response` or a
  `WebAssembly.Module`, and writes nothing to `globalThis` (0.2 set
  `require`, `__filename` and `__dirname` in Node, which the Emscripten glue
  does not need). `GudhiPersistentCohomology`, `GudhiAlphaComplex`,
  `getDefaultInstance`, `initialize`, `isInitialized` and `dispose` are gone.
- **Names.** Functions are named for what they return (`xComplex`,
  `xPersistence`, `diagramX`); variants are options. `coeff` (was
  `coeffField`, `modulus`, `prime`), `d` / `dim` / `maxDim` /
  `maxSimplexDim`, one cutoff per scale (`maxEdgeLength`, `maxRadius`,
  `maxSquaredRadius`, `maxSquaredRelaxation`, `maxEpsilon`, `stepSize` and
  `maxSteps`), `neighbors`, `axes`, `normals`, `growth`, `landmarks`.
- **Data.** Point clouds `{ coords: Float64Array, d }` (`pointCloud(rows)`),
  distance matrices `{ distances }`, images and volumes `{ values, shape }`
  in NumPy's order (a `dimensions` list of 0.2 is reversed). Complexes
  `{ vertices, offsets, filtrations, scale }`; diagrams
  `{ pairs, scale, coeff }` with `pairs[k]` the pairs of `H_k` as
  `[birth, death, …]`. Every result is plain data that survives
  `postMessage` (`test/plain_data.test.mjs`).
- **Removed.** The complex handles (`build…Handle`, `ComplexHandle`,
  `complexHandleCount`; `xPersistence(…, { complex: true })` returns the
  complex), the greedy Wasserstein methods (the cost of a greedy matching,
  not the Wasserstein distance), the diagram helpers (`lifetime`,
  `isEssential`, `filterPairsByLifetime`, `groupPairsByDimension`,
  `getEssentialFeatures`, `createPersistenceDiagram`), the coordinate helpers,
  `simplexVertices`, `flatComplexStats`, `materialize(pairs)`, the
  validators, `ValidationError`, the Rips and Delaunay–Čech pipelines
  (`ripsPersistence` and `cechPersistence` give their diagrams), and the raw
  embind exports nothing calls (`computeWeightedAlphaComplex3D` and the
  vector forms of the landscape, image, zigzag and Betti functions).
- **Errors.** A bad argument is a `TypeError` (wrong type) or a `RangeError`
  (out of range) naming the parameter; input an engine refuses is a
  `RangeError` with the engine's message (C++ `std::invalid_argument` and
  `std::domain_error`, the Rust core's "invalid input"); a size limit or an
  engine failure is an `Error`. The "… computation failed: " prefixes are
  gone.
- **Diagram distances** (row u1, "both"): `diagramWasserstein(D, E,
  { order, internalP })` (`order` required, `internalP` default `Infinity`)
  and `diagramBottleneck(D, E)`, on one homology dimension's pairs, return
  `{ distance, matching }`: `@topolab/ot-wasm`'s signatures, defaults,
  checks and messages, and its code: `rust/ot-diagram` is a verbatim copy of
  ot-core's `persistence.rs`, `emd.rs`, `emd/assignment.rs`, `util.rs` and
  `error.rs` at ot-wasm 24b6ee2, checked by `scripts/sync-ot-diagram.mjs
  --check` in `npm test`. tda-core's own port (from ot-wasm d7a97ba) is
  removed, and with it its refusal of transport problems above 2^24 arcs,
  which ot-core does not have.
- **Coefficient fields:** any prime up to 2^31 − 1 (was 46337, GUDHI's
  32-bit limit). The Rust core now multiplies in 64 bits and computes
  inverses by Fermat above 2^16; the C++ reducer already multiplied in 64
  bits. 2^31 − 1 is prime and the largest `int` an embind argument carries;
  every field operation is exact up to it (sums below 2^32, products below
  2^62). Tested at the bound in Rust (Rips, cubical volumes,
  representatives against brute force), natively (RP^2 against GUDHI's
  Z/3) and through the wasm.
- **Order.** Every simplex lists its vertex ids in increasing order (0.2
  listed them decreasing, as GUDHI's C++ simplex tree does), in complexes
  and in messages, and every complex comes in one documented order: value,
  then dimension, then lexicographic on the increasing vertex lists (0.2: a
  simplex tree's order for the alpha and Delaunay–Čech complexes, colex for
  the others). A function that takes simplices accepts each simplex's
  vertices in any order and sorts them; a vertex listed twice is a
  `RangeError` (`flatten` included). Every set of simplices and every value
  is unchanged; diagrams are unchanged as multisets, and the order of the
  pairs within a dimension follows the new order where values tie.
- **Scales.** `ellipsoidCechComplex` reports the radius (half the 0.2
  values), the scale of every Čech complex; its cutoff is `maxRadius`.
- **Betti numbers and curves** are read off a diagram in TypeScript
  (`bettiNumbers(diagram, t)`, `bettiCurve(diagram, grid)`).
  `persistenceLandscape` returns every layer up to `layers`;
  `persistenceImage` returns `{ values, shape: [rows, columns], bounds }`.
  `zigzagPersistence(ops)` returns the bars on operation indices and, when
  every operation has a value, on the values, from one reduction.
  `volumeOptimalCycles(complex, { dim, pair })` (`dim` is the homology
  dimension, 0.2's `ambientDim − 1`).
- **`./ladder`:** `load` / `unload` / `isLoaded` / `version` (the crates are
  versioned 0.3.0, so `version()` is the package's), `{ dim, coeff }`,
  `ripsThinningLadder({ coords, d }, { keep, edgeLengths, maxSimplexDim })`,
  `intervalName`; the engine's "invalid input" is a `RangeError`.
- **`./mapper`:** `mapper({ coords, d }, options)` and `MAPPER_SCHEMA_ID`;
  the pipeline steps are internal. Records name the engine
  `@topolab/tda-wasm`.
- **Coupled alpha:** `coupledAlphaComplex(points, { colors,
  maxSquaredRadius, maxSimplexDim })`. There is no `coupledAlphaPersistence`:
  the whole complex has the diagram of `alphaPersistence` of all the points,
  and its use is the inclusion of the survivors' subcomplex. The 161 research
  records of 2026-10-09 (10,886 simplices) replay through the new call with
  the same simplices and value bits.
- **Size.** The release `dist/tda.wasm` is 1,591,401 bytes (gzip -9:
  572,668; brotli -q 11: 427,570), 24,664 fewer than 0.2 with the issue #21
  fix (1,616,065), with Emscripten 4.0.15 and Rust 1.98.1; the glue
  `dist/tda.mjs` is 106,727 bytes. The ladder engine
  `dist/ladder/tda_ladder_bg.wasm` is 179,426 bytes.
- **Fixed on the way:** the wasm stack pointer is restored after a C++
  exception reaches JavaScript (a few thousand refused calls trapped the 0.2
  module); the k-fold cover's refusals of its input are `RangeError`s;
  `bettiNumbers` counts the essential classes at `t = Infinity`.

#### Inherited conventions

Kept, because they are good practice or forced by the mathematics: alpha,
coupled alpha and k-fold values on the squared-radius scale (weighted alpha
values are negative at the vertices, where no radius exists); `death =
Infinity` for essential classes; `internalP = Infinity` (GUDHI's L∞ ground
metric) as the default; GUDHI's bitmap numbering of cubical cells (the same
integers, row-major in NumPy's order); the strict lower triangle of a
distance matrix (GUDHI and Ripser read it); a Rips filtration cut at the
enclosing radius by default and `maxDim` 1 by default (ripser.py); the
T-construction by default for images; zero-length pairs left out.

Dropped: GUDHI's coefficient cap of 46337 (now any prime up to 2^31 − 1);
GUDHI's simplex-tree order for the alpha and Delaunay–Čech complexes (now
the documented filtration order); the decreasing vertex order within a
simplex and the colex order of equal values (GUDHI's C++ simplex tree and
Ripser's combinatorial numbering use them inside; GUDHI's Python interface
and Dionysus list a simplex's vertices increasing, so 0.2's lists came out
reversed next to theirs); a default Wasserstein order (GUDHI 1, Dionysus and
giotto-tda 2: `order` is required); GUDHI's long names and the class; the
flat `[dimension, birth, death]` list (now one array per dimension, as
ripser's `dgms`) and the matching of all dimensions together in the
distances; GUDHI's fastest-axis-first `dimensions` of images (now NumPy's
`shape`); twice the radius on the ellipsoidal Čech complex (the reference
implementation's conversion to the Rips scale); the zigzag's `-1` death
index and snake_case fields; `ambientDim` for volume-optimal cycles;
`ValidationError` and its codes; the writes of `require`, `__filename` and
`__dirname` to `globalThis` in Node.

#### Migration table

##### What changes everywhere

| 0.2 | 0.3 |
|---|---|
| package `tda-wasm` | `@topolab/tda-wasm` (`"private": true` until the first publish) |
| `new GudhiPersistentCohomology()`, `await g.initialize(options)`, then methods | `import * as tda from '@topolab/tda-wasm'; await tda.load(source?)`, then plain functions |
| flat coordinates and a `dimension` argument; `Point3D[]`; `[x, y, z, w]` | a point cloud `{ coords: Float64Array, d }`; `pointCloud(rows)` converts nested arrays; alpha weights are the `weights` option |
| pairs `Float64Array [dimension, birth, death] * m` | a diagram `{ pairs, scale, coeff }`, `pairs[k] = [birth, death, …]` for `H_k`, one array per dimension (empty ones included) |
| `{ vertices, offsets, filtrations }` | the same arrays plus `scale`, the quantity the values measure |
| `coeffField`, `modulus`, `prime`, `p` | `coeff`, any prime up to `2^31 − 1` (was 46337) |
| `dimension` (coordinates per point) | `points.d` |
| `maxSimplexDimension` | `maxSimplexDim` |
| `threshold` (Rips), `maxFiltration` (ellipsoid), `maxEps` (wing), `maxAlphaSquare` (witness) | `maxEdgeLength`, `maxEdgeLength` / `maxRadius`, `maxEpsilon`, `maxSquaredRelaxation` |
| `dimensions` / `width, height(, depth)` of an image, fastest axis first | `{ values: Float64Array, shape }`, NumPy's order: `shape` is `[height, width]` (`[depth, height, width]`), so reverse a `dimensions` list |
| `ValidationError` (an `Error` named so), `Error` with a prefix such as `"Rips complex computation failed: "` | `TypeError` (wrong type) or `RangeError` (out of range) naming the parameter; `Error` with the engine's own message for a failure inside an engine |
| alpha and Delaunay–Čech complexes in a simplex tree's order; the others by value, dimension, then colex (largest vertices compared first) | every complex in one order: value, then dimension, then lexicographic on the increasing vertex lists (smallest vertices compared first) |
| each simplex's vertices decreasing (`[2, 1, 0]`) in every complex, and in messages | increasing (`[0, 1, 2]`), as GUDHI's Python interface and Dionysus list them; inputs may list them in any order (sorted), a vertex listed twice is a `RangeError`; `flatten` sorts each list |
| `withSimplices: true` and `{ pairs, complex, extras }` | `complex: true` and the diagram with a `complex` field (the builder's result, extras included) |
| `dist/persistent_cohomology.{mjs,wasm}`, `tda-wasm/dist/*` | `@topolab/tda-wasm/tda.wasm` and `@topolab/tda-wasm/ladder.wasm`; every other built file is private |
| `tda-wasm/persistent_cohomology`, `tda-wasm/persistent_cohomology_types`, `tda-wasm/types` | `@topolab/tda-wasm` |

##### Loading

| 0.2 | 0.3 |
|---|---|
| `new GudhiPersistentCohomology()` + `await g.initialize(options)` | `await load(source?)` |
| `await getDefaultInstance(options)` | `await load(source?)` |
| `initialize({ wasmBinary })`, `initialize({ locateFile })` | `load(bytes)`, `load(url)` (also a `Response` or a `WebAssembly.Module`) |
| `g.isInitialized()` | `isLoaded()` |
| `g.dispose()` | `unload()` |
| (none) | `version()` |
| `GudhiAlphaComplex` | removed: `load()` and the functions |

##### Complexes

| 0.2 | 0.3 |
|---|---|
| `computeRipsComplex(points, dimension, maxEdgeLength, maxSimplexDimension)` | `ripsComplex({ coords, d }, { maxEdgeLength, maxSimplexDim })` |
| `computeRipsComplexFromDistanceMatrix(matrix, numPoints, maxEdgeLength, maxSimplexDimension)` | `ripsComplex({ distances }, { maxEdgeLength, maxSimplexDim })` |
| `computeCechComplex(points, dimension, maxRadius, maxSimplexDimension)` | `cechComplex(points, { maxRadius, maxSimplexDim })` |
| `computeDelaunayCechComplex(points, dimension, maxRadius, maxSimplexDimension)` | `delaunayCechComplex(points, { maxRadius, maxSimplexDim })` |
| `computeWeightedAlphaComplex(points, maxSquaredRadius)` | `alphaComplex({ coords, d: 3 }, { weights, maxSquaredRadius })` |
| `computeCoupledAlphaComplex2D(points, colors, maxSquaredRadius, maxSimplexDimension)` | `coupledAlphaComplex({ coords, d: 2 }, { colors, maxSquaredRadius, maxSimplexDim })` |
| `computeEuclideanWitnessComplex(points, dimension, numLandmarks, maxAlphaSquare, maxSimplexDimension)` | `witnessComplex(points, { landmarks, maxSquaredRelaxation, maxSimplexDim })` |
| `computeKFoldCoverComplex(points, k, maxSquaredRadius, maxSimplexDimension)` | `kFoldCoverComplex({ coords, d: 3 }, { k, maxSquaredRadius, maxSimplexDim })` |
| `computeEllipsoidRipsComplex(points, dimension, neighborhoodSize, axesMode, maxSimplexDimension, maxFiltration)` | `ellipsoidRipsComplex(points, { neighbors, axes, maxEdgeLength, maxSimplexDim })` |
| `computeEllipsoidCechComplex(points, dimension, neighborhoodSize, axesMode, maxSimplexDimension, maxFiltration)` | `ellipsoidCechComplex(points, { neighbors, axes, maxRadius, maxSimplexDim })`: values are the radius, half the 0.2 values; pass `maxRadius: maxFiltration / 2` |
| `computeEllipsoidGeometry(points, dimension, neighborhoodSize, axesMode)` | `ellipsoids(points, { neighbors, axes })` |
| `computeWingComplex(points2d, q, theta, normalsOrK, maxSimplexDimension, maxEps)` | `wingComplex({ coords, d: 2 }, { q, theta, normals, maxEpsilon, maxSimplexDim })` |
| `computeWingGeometry(points2d, q, theta, normalsOrK)` | `wings(points, { q, theta, normals })` |
| `computeBoxFiltration(points, dimension, stepSize, alpha, maxSteps, maxSimplexDimension, includeBoxes)` | `boxFiltration(points, { stepSize, growth, maxSteps, maxSimplexDim, boxes })`; the result's `alpha` is `growth` |
| `computeCubicalComplex(dimensions, data)` | `cubicalComplex({ values, shape: [...dimensions].reverse() })`; the result's `dimensions` (of each cell) is `dims`, its `shape` NumPy's order |
| `computeCubicalComplex2D(imageData, width, height)` | `cubicalComplex({ values, shape: [height, width] })` |
| `computeCubicalComplex3D(volumeData, width, height, depth)` | `cubicalComplex({ values, shape: [depth, height, width] })` |
| `build…Handle(…)`, `ComplexHandle`, `handle.persistence()`, `handle.simplices()`, `handle.dispose()`, `complexHandleCount()` | removed: `xComplex(…)` returns plain arrays; `persistence(complex)`; `xPersistence(…, { complex: true })` |

##### Persistence

| 0.2 | 0.3 |
|---|---|
| `computePersistence(complex, coeffField)` | `persistence(complex, { coeff })` |
| `computeRipsPersistence(points, dimension, maxDim, threshold, modulus)` | `ripsPersistence({ coords, d }, { maxDim, maxEdgeLength, coeff })` (`maxDim` defaults to 1) |
| `computeRipsPersistenceFromDistanceMatrix(matrix, numPoints, maxDim, threshold, modulus)` | `ripsPersistence({ distances }, { maxDim, maxEdgeLength, coeff })` |
| `computeRipsPersistenceWithRepresentatives(points, dimension, maxDim, threshold, modulus, { kind, dimensions })` | `ripsPersistence(points, { maxDim, maxEdgeLength, coeff, representatives: { kind, dims } })`; the result's `representatives` |
| `computeRipsPersistenceWithRepresentativesFromDistanceMatrix(…)` | `ripsPersistence({ distances }, { …, representatives })` |
| `computeRipsPipeline(points, dimension, maxEdgeLength, maxSimplexDimension, coeffField, options)` | `ripsPersistence(points, { maxDim: maxSimplexDimension - 1, maxEdgeLength, coeff })`, and `ripsComplex` for the complex |
| `computeCechPipeline(points, dimension, maxRadius, maxSimplexDimension, coeffField, options)` | `cechPersistence(points, { maxRadius, maxSimplexDim, coeff, complex })` |
| `computeDelaunayCechPipeline(…)` | `cechPersistence(…)` (the same diagram; for points in dimension 1 to 3 it is computed on the Delaunay–Čech complex) |
| `computeWeightedAlphaPipeline(points, maxSquaredRadius, coeffField, options)` | `alphaPersistence(points, { weights, maxSquaredRadius, coeff, complex })` |
| `computeKFoldCoverPipeline(points, k, maxSquaredRadius, maxSimplexDimension, coeffField, options)` | `kFoldCoverPersistence(points, { k, maxSquaredRadius, maxSimplexDim, coeff, complex })`; the mosaic and the diagnostics come with `complex` |
| `computeEllipsoidRipsPipeline(…, coeffField, options)` | `ellipsoidRipsPersistence(points, { neighbors, axes, maxEdgeLength, maxSimplexDim, coeff, complex })` |
| `computeEllipsoidCechPipeline(…, coeffField, options)` | `ellipsoidCechPersistence(points, { neighbors, axes, maxRadius, maxSimplexDim, coeff, complex })` (radius scale) |
| `computeWingPipeline(…, coeffField, options)` | `wingPersistence(points, { q, theta, normals, maxEpsilon, maxSimplexDim, coeff, complex })` |
| `computeBoxFiltrationPipeline(…, coeffField, options)` | `boxFiltrationPersistence(points, { stepSize, growth, maxSteps, maxSimplexDim, boxes, coeff, complex })` |
| `computeCubicalPersistence(dimensions, data, coeffField)` | `cubicalPersistence({ values, shape: [...dimensions].reverse() }, { coeff })` |
| `computeCubicalPersistence2D(imageData, width, height)` | `cubicalPersistence({ values, shape: [height, width] })` |
| `computeCubicalPersistenceFromVertices2D(vertexData, width, height)` | `cubicalPersistence({ values, shape: [height, width] }, { construction: 'V' })` |
| `computeZigzagPersistence(operations)` → `{ bars: { dimension, birth_index, death_index }[] }` | `zigzagPersistence(ops).indexPairs[k]`, `[birth, death, …]`, `Infinity` (was -1) for a bar alive after the last operation |
| `computeFilteredZigzagPersistence(operations)` → `{ bars: { dimension, birth_value, death_value }[] }` | `zigzagPersistence(ops).pairs[k]`, present when every operation has a value |
| `createInsertOp(cellId, boundary, dimension, filtration)` | `insertOp(cell, boundary, dim, value?)` → `{ type: 'insert', cell, boundary, dim, value }` |
| `createRemoveOp(cellId, filtration)` | `removeOp(cell, value?)` → `{ type: 'remove', cell, value }` |
| `computeVolumeOptimalCycle(complex, ambientDim, birth, death)` | `volumeOptimalCycles(complex, { dim: ambientDim - 1, pair: [birth, death] })` |
| `computeVolumeOptimalCyclesMergeTree(complex, ambientDim)` | `volumeOptimalCycles(complex, { dim: ambientDim - 1 })`; the result's `dimension` is `dim`, `method` is removed |

##### Reading diagrams

| 0.2 | 0.3 |
|---|---|
| `computeBettiNumbers(complex, value, coeffField)` | `bettiNumbers(persistence(complex, { coeff }), value)` (read off the diagram, no module needed; one entry per dimension of the diagram) |
| `computeBettiCurve(complex, values, coeffField)` | `bettiCurve(persistence(complex, { coeff }), values)` |
| `computePersistenceLandscape(pairs, level, evaluationPoints)` | `persistenceLandscape(D.pairs[k], { grid, layers })[level - 1]`: one dimension's pairs, every layer up to `layers` |
| `computePersistenceImage(pairs, resolution, bounds, sigma, weightPower)` → `{ image, width, height, bounds }` | `persistenceImage(D.pairs[k], { resolution, bounds, sigma, weightPower })` → `{ values, shape: [rows, columns], bounds }`; a two-element `resolution` is `[rows, columns]` (was `[width, height]`), `bounds` defaults to `'auto'` |
| `computeBottleneckDistance(pairs1, pairs2)` (every dimension matched together) | `diagramBottleneck(D.pairs[k], E.pairs[k]).distance`, one dimension at a time |
| `computeBottleneckDistanceForDimension(pairs1, pairs2, k)` | `diagramBottleneck(D.pairs[k], E.pairs[k]).distance` |
| `computeWassersteinDistance(pairs1, pairs2, q = 2)` (every dimension matched together) | `diagramWasserstein(D.pairs[k], E.pairs[k], { order: q }).distance`, one dimension at a time; `order` has no default |
| `computeWassersteinDistanceForDimension(pairs1, pairs2, k, q = 2)` | `diagramWasserstein(D.pairs[k], E.pairs[k], { order: q }).distance` (`internalP` defaults to `Infinity`, the 0.2 metric) |
| `computeWassersteinDistanceGreedy`, `computeWassersteinDistanceForDimensionGreedy` | removed (the cost of a greedy matching, not the Wasserstein distance): `diagramWasserstein` |

##### Helpers

| 0.2 | 0.3 |
|---|---|
| `materialize(complex)` | `materialize(complex)` |
| `materialize(pairs)` → `PersistencePair[]` | removed: `D.pairs[k]` lists the pairs of `H_k` |
| `materialize(cycles)` → `VolumeOptimalCycleResult[]` | `materialize(cycles)` → `VolumeOptimalCycle[]` (`dim`, no `method`) |
| `materialize(representatives)` → `RipsRepresentative[]` | `materialize(result.representatives)` (`dim` for `dimension`; `pairIndex` within the pairs of that dimension) |
| `flatten(simplices)` | `flatten(simplices, scale?)` (the complex carries `scale`, `'value'` by default) |
| `simplexVertices(complex, i)` | `Array.from(c.vertices.subarray(c.offsets[i], c.offsets[i + 1]))` |
| `flatComplexStats(complex)` | removed: the counts come from `offsets` |
| `lifetime`, `isEssential`, `filterPairsByLifetime`, `groupPairsByDimension`, `getEssentialFeatures`, `createPersistenceDiagram` | removed: a diagram is already grouped by dimension; each of the others is a line on `D.pairs[k]` |
| `pointsToCoordinates`, `coordinatesToPoints`, `validateCoordinates` | `pointCloud(rows)`; the functions check their input |
| `validateCubicalInput`, `validateZigzagOperations`, `operationsToFlat`, `ZigzagOpType` | removed: the functions check their input |
| `handleFinalizerStats` | removed |

##### Types

| 0.2 | 0.3 |
|---|---|
| `Point3D`, `WeightedPoint3D` | `PointCloud` and the `weights` option |
| `FlatSimplices`, `ComplexResult` | `Complex` |
| `ComplexLike` | `ComplexLike` (with an optional `scale`) |
| `CubicalCells` | `CubicalComplex` |
| `KFoldCoverResult`, `KFoldExtras` | `KFoldCoverComplex` |
| `BoxFiltrationResult`, `BoxExtras` | `BoxFiltration` |
| `EllipsoidAxesMode` | `EllipsoidAxes` |
| `PersistencePair`, `PersistenceDiagram`, `Diagram` (pairs in either form) | `Diagram` (`{ pairs, scale, coeff }`) |
| `PipelineOptions`, `PipelineResult` | `BuilderPersistenceOptions`, `BuilderPersistence` (`persistence()` takes `PersistenceOptions`, `{ coeff }`) |
| `RipsRepresentativesOptions`, `RipsRepresentativeKind` | `RepresentativesOptions` (`kind`, `dims`) |
| `RipsRepresentatives` (with `pairs`) | `RipsRepresentatives` (with `dims`, `pairIndex`, `births`, `deaths`) in `RipsPersistence` |
| `VolumeOptimalCycleResult` | `VolumeOptimalCycle` |
| `ZigzagOperation`, `ZigzagBar`, `FilteredZigzagBar`, `ZigzagPersistenceResult`, `FilteredZigzagPersistenceResult` | `ZigzagOp` (`InsertOp`, `RemoveOp`), `ZigzagPersistence` |
| `ModuleOptions` | `LoadSource` |
| `ValidationError` | `TypeError`, `RangeError` |
| `GudhiPersistentCohomologyModule`, `GudhiAlphaModule`, `RawRipsRepresentatives`, `HandleModule` | removed (the module is private) |

##### `@topolab/tda-wasm/ladder`

| 0.2 | 0.3 |
|---|---|
| `tda-wasm/ladder` | `@topolab/tda-wasm/ladder` |
| `await initLadder(source)` | `await load(source?)`; also `unload()`, `isLoaded()` |
| `ladderVersion()` | `version()` (the package version) |
| `ladderIntervalName(iv)` | `intervalName(iv)` |
| `{ dimension, prime }` (`LadderOptions`) | `{ dim, coeff }` |
| `ripsThinningLadder(points: number[][], { keep, thresholds, maxDim })` | `ripsThinningLadder({ coords, d }, { keep, edgeLengths, maxSimplexDim })` |
| `IntervalApproximation.dimension`, `.prime`; `CL4Decomposition.dimension`, `.prime` | `.dim`, `.coeff` |
| `TypeError` for every refusal | `TypeError` (wrong type), `RangeError` (out of range, or the engine's "invalid input"), `Error` (an engine failure) |
| `generator: "tda-wasm/ladder 0.1.0 …"` in a CPD record | `"@topolab/tda-wasm/ladder 0.3.0 …"` |

`ripsThinningLadder`, `intervalApproximation`, `connectedPersistenceDiagram`,
`decomposeCL4`, `courseRank`, `cl4Catalogue`, `clnCatalogue` and
`flattenLadderFiltration` keep their names.

##### `@topolab/tda-wasm/mapper`

| 0.2 | 0.3 |
|---|---|
| `computeMapper(points, dimension, options)` (root or `tda-wasm/mapper`) | `mapper({ coords, d }, options)` from `@topolab/tda-wasm/mapper` only |
| `buildIntervalCover`, `buildNerve`, `evaluateLens`, `lensRange`, `makeClusterer`, `pullBack`, `squaredDistance`, `thresholdComponents`, `validateCoverOptions`, `MAPPER_ENGINE`, `MAPPER_MILESTONE`, `MAPPER_NOTES` | internal |
| `MAPPER_SCHEMA_ID` and the record types | unchanged |
| `provenance.engine: "tda-wasm"` in a record | `"@topolab/tda-wasm"` |
| `Error` for every refusal | `TypeError` / `RangeError` naming the option (`cover.intervals`, `filter.axis`, `cluster.epsilon`, …) |

### Fixed: Geogram calls with a global `module` binding (2026-10-10)

- **Every call that reached Geogram threw when a global `module` existed**
  (issue #21; Vitest's module runner, CommonJS wrappers, some bundler shims;
  browsers and plain ES modules in Node were not affected): weighted alpha,
  Delaunay–Čech, the Čech pipeline and handle in dimensions 1 to 3 and the
  k-fold cover failed with "Cannot read properties of undefined (reading
  'module')". `GEO::initialize()` in the vendored Geogram ran an `EM_ASM`
  block that tested `this.module`, and `this` is undefined in the ES module
  the build emits. The block was written to mount the host's working
  directory and root directory (NODEFS) under node.js; it is removed, as a
  third `tda-wasm patch` (`third_party/geogram_delaunay/README.md`,
  THIRD_PARTY_LICENSES.md). A latent hazard, not a past exposure: the body
  could not run, and NODEFS is not linked, so no host directory was mounted.
  It was the only `EM_ASM`, `EM_JS` or `emscripten_run_script` in the vendored
  sources, `src/` and `rust/`.
- Tests: `test/global_module.test.mjs` (28). With `globalThis.module` set to
  `{}` and to `{ exports: {} }`, each of 13 entry points, called first on a
  fresh engine, returns what it returns without the global; the glue has no
  `FS.mount(NODEFS` and no `this.module`. 27 of the 28 fail on main.
- **Size:** `persistent_cohomology.mjs` shrinks by 758 bytes to 109,181
  (gzip -9 −279, brotli -q 11 −226) and `persistent_cohomology.wasm` by 59
  bytes to 1,616,065 (gzip -9 −6, brotli -q 11 −486), measured against main
  the same day, same toolchain. The build flags are unchanged: they never
  linked NODEFS, and Emscripten's in-memory file system stays, since the
  module still imports 14 file syscalls (open, stat, getdents, mkdir, ...).

### Added: CL(4) decomposition compared with commutazzio, without FZZ (2026-10-10)

- `benchmarks/ladder_decomposition/`: `decomposeCL4` against commutazzio
  0.5.2's CL(4) decomposition, agreement and timings, with `RESULTS.md`
  generated from the results files. commutazzio is installed with
  `--no-deps` and without fzzpy, so FZZ is not installed and never runs: the
  installer fails if `import fzzpy` or `import fzz` succeeds, and the worker
  checks `sys.modules` after every call (590 responses checked, none with
  either loaded). 471 of 471 decompositions agree (115 ladder filtrations
  with n ≤ 4 over GF(2), GF(3), GF(5); the 42 realized bricks also over
  GF(7), GF(11), GF(32749)). Timings, median of 5 alternated rounds on one
  machine with other jobs running: commutazzio's time is 27.0× to 50.4× ours
  at GF(2) on 4 inputs, 3,429× at GF(32749) on one. THIRD_PARTY_LICENSES.md,
  docs/LADDER.md, docs/REFERENCES.md and WASM_HONESTY.md say so, and scope
  their "source not read" statements to the writing of the engine (for this
  benchmark, commutazzio's `setup.py` was read and its package searched for
  `fzz`).

### Added: planar coupled alpha complex (2026-10-10)

- **`computeCoupledAlphaComplex2D(points, colors, maxSquaredRadius?,
  maxSimplexDimension = 3)`**: the coupled alpha complex of a planar
  two-colour cloud (Reani–Bobrowski, arXiv:2105.08113, Definition 3.1), as
  typed arrays in the documented order, valued by squared radius. Colour 0
  marks the survivors: their full sub-complex is their own alpha complex, and
  the whole complex has the homotopy type of the union of all the balls, so
  one call gives both rows of a survivor-to-original commutative ladder for
  `tda-wasm/ladder`. A bounded solver written in this repository
  (`src/geom/coupled_alpha_2d.hpp`): at most 24 points, dimension 0 to 3,
  floating point with a 1e-12 relative tolerance. The cutoff is inclusive and
  0 is a real cutoff. Written on 2026-10-09 on an unmerged branch and ported
  to the typed-array API; the port gives the same simplices and value bits as
  the original build.
- Tests: `test/native/test_coupled_alpha.cpp` (7, ASan/UBSan: a disk and
  halfspace arrangement feasibility oracle on every subset of four clouds,
  F2 image ranks of the inclusion maps against the Čech backend) and
  `test/coupled_alpha.test.mjs` (7, including the CL(4) decomposition of
  the two-row ladder). Docs: `docs/COUPLED_ALPHA_2D.md`, REFERENCES.md,
  WASM_HONESTY.md row "Coupled alpha".
- **Size:** `persistent_cohomology.wasm` grows by 19,893 bytes to 1,616,124
  (gzip -9 +9,611, brotli -q 11 +6,508; measured against main the same day,
  same toolchain). The builder's `long double` is binary128 in software in
  WebAssembly.

### Fixed: provenance notices and statements (2026-10-10)

- **Deleted `ellipsoid_pair_birth_gh12`** (`src/geom/ellipsoid_complex.hpp`,
  test-only, never in the module). It followed `find_intersection_radius` of
  `a-zeg/ellipsoids`, which has no licence, statement by statement (the same
  defaults, the same bracket, the last probe returned); the early exit of
  `ellipsoid_min_k` served only it and is gone too. The one test that used it,
  `pair_birth_enclosure_is_certified_and_tight`, now checks the definition:
  the K-function is negative 1e-6 relative below the certified enclosure and
  non-negative 1e-6 relative above it. The reference stays an external
  oracle: its numbers, recorded by running it out of tree, are unchanged in
  `test/native/ellipsoid_fixture.hpp`.
- **LEMON:** the network simplex pivot of the Wasserstein distance
  (`rust/tda-core/src/diagram/emd.rs`, ported from ot-wasm) is a Rust
  translation of LEMON 1.3.1's `NetworkSimplex` (Boost Software License 1.0);
  its header said it was not. The file names the functions that follow
  LEMON, THIRD_PARTY_LICENSES.md carries LEMON's notice and licence text, and
  the crate `tda-core` is licensed `MIT AND BSL-1.0`. The npm package stays
  MIT (`emd.rs` is not in it, and BSL-1.0 does not require its notice with
  object code).
- **GUDHI:** `src/geom/sampling.hpp` is still an edited port of GUDHI
  3.11.0's `choose_n_farthest_points` (MIT, Copyright (C) 2016 Inria), with
  ties to the smallest index since 2026-10-05. The file carries GUDHI's notice
  again, and THIRD_PARTY_LICENSES.md GUDHI's licence. The Čech value rule is
  credited to GUDHI's `MEB_filtration.h` and the witness complex's face check
  to `all_faces_in`; "no GUDHI code" statements now say that no GUDHI header
  is compiled and one file is a port.
- **Geogram:** THIRD_PARTY_LICENSES.md, which ships in the npm package and in
  the release bundle, reproduces the Inria notice of the compiled PSM sources
  (BSD-3 asks for it with the binary); the vendored LICENSE is the PSM
  repository's (Bruno Levy). `test/audit_regressions.test.mjs` checks that the
  packed notice file carries the Inria, GUDHI and LEMON texts.
- **Wording:** the zigzag conversion is described as written from the Dey–Hou
  paper after reading Dionysus 2's `zigzag-cone.h` (BSD-3) as prior art,
  instead of "clean-room"; commutazzio's licence statements are given as they
  are (MIT in `setup.py` and at the head of `LICENSE`, GPL-3.0 in the README
  and the rest of `LICENSE`). The 46337 field limit is documented as GUDHI's
  compatibility limit (the arithmetic is 64-bit), and the zigzag read-back as
  the loop in `compute`.

### Changed: repository prepared for publication (2026-10-10)

- `package.json`: `"private": true` until the package is published (it
  blocks `npm publish`; `npm pack` still works), and `engines` is `>=22`
  (was `>=18`). CI tests Node 22 and 24 instead of Node 20, which reached end
  of life on 2026-04-30; `npm test` passes on both.
- CI: third-party actions pinned by commit SHA, the binaryen download
  checked against its SHA-256, the TypeDoc reference built on every run, and
  the tag release bundle carries LICENSE, THIRD_PARTY_LICENSES.md and the
  vendored licence files next to `dist/`.
- Benchmark results and their generators record paths relative to the
  checkout or as placeholders (`<dist>`, `<python env>`), and
  `test/no_local_paths.test.mjs` fails on a tracked file that contains a
  macOS home or temporary directory path. `RHOMBOID_ORACLE` (the Python comparison's
  k-fold rows) and `HOMCLOUD_PYTHON` (HomCloud fixtures and the two live
  HomCloud tests) have no local default any more.
- Docs: SECURITY.md and CONTRIBUTING.md; install is build-from-source plus
  the packed-tarball route; "first public implementation" (wing complex, box
  filtration) replaced by the dated facts the repository records; the
  commutazzio statements agree (not used while `ladder/` was written, run
  afterwards as an external benchmark, never included or depended on);
  CITATION.cff marks 0.2.0 unreleased.
- Removed the commutazzio comparison benchmark
  (`benchmarks/ladder_commutazzio`): it ran FZZ, whose licence restricts use
  to academic research.
- History rewritten on 2026-10-10: old vendored headers, old build outputs and
  old internal notes removed from past commits. Every commit ID changed; the
  IDs cited in this repository are updated.

### Fixed: oracle inputs that depended on the Node version (2026-10-10)

The landscape and size-sweep oracles (`test/landscape.test.mjs`,
`test/sweep_sizes.test.mjs`) compare outputs bit for bit, and their random
inputs took values from V8's `Math.log`, `Math.sin`, `Math.cos` and `**`. Those
are not correctly rounded and changed between V8 versions: on the same
arguments Node 20 differs from Node 22 and 24 in log, sin, cos, exp and pow,
and Node 22 from Node 24 in pow. On Node 20, the CI's Node, 8 tests failed
with the module unchanged. The generators now read those values from frozen
files (`test/fixtures/landscape/exp_draws.json`,
`test/fixtures/sweep_sizes/frozen.json`), written by each directory's
`freeze.mjs` on Node 24, which recorded the oracles; the random streams are
unchanged, so the recorded outputs still hold. Both files pass, 293 of 293,
on Node 20, 22 and 24 (`test/fixtures/frozen_math/f64.mjs` explains the rule).

### Fixed: `using` on complex handles in engines without Symbol.dispose (2026-10-06)

A `ComplexHandle` carried its dispose method only under `Symbol.dispose`, and
only when the engine defined it as this module loaded. Released Safari and
Safari on iOS have no Symbol.dispose (MDN compatibility data, 2026-10), and
code that esbuild (so Vite) or Babel compiles from `using` looks the method up
under `Symbol.for("Symbol.dispose")` there: `using handle = ...` threw "Object
not disposable" and the complex stayed in wasm memory until the finalizer ran,
if it ran. A Symbol.dispose that an app polyfills after importing this package
(as the TypeScript documentation's `Symbol.dispose ??= Symbol(...)` in an
entry module does) was not honoured either. Handles now carry the method under
`Symbol.for("Symbol.dispose")` always and under Symbol.dispose whenever one
exists when the handle is created (`src/dispose_keys.ts`). Verified with
esbuild 0.28's own output for a Safari 18 target (before: "Object not
disposable", one live handle; after: freed); `test/dispose_symbol.test.mjs`
runs TypeScript's emitted `using` code and esbuild's lookup against stand-ins
for an engine without Symbol.dispose and with a late polyfill (4 of 5 cases
fail before the fix).

### Size sweeps against Python; persistence landscapes and the builders' small-input costs (2026-10-05, feat/sweep-and-landscape)

**Size sweeps.** The Python comparison (`benchmarks/python_comparison`) timed
every function at two sizes, S and L. `run_bench.py --plan sweep` runs every
family at 6 to 9 roughly log-spaced sizes, from tiny inputs (10 points, 10
pairs, 8x8 images, 4^3 volumes, 27 zigzag operations), where the fixed cost of
a call dominates, to L or beyond (162 groups): the same generators, seed and
protocol, the S and L inputs as points of each sweep, scale parameters on the
power law through their S and L values, calls under 25 ms timed in batches on
both sides, 5 rounds over 1 s and 3 over 3 s, a 10 s cap per call.
`sweep_report.py` renders SWEEP.md: per function a table of size, ours, every
counterpart and the ratios, the crossover where a ratio crosses 1, and every
(function, size) not faster. The S/L report (RESULTS.md) is kept.

**What the first sweep found (a0addb98).** On a0addb98
(`results/sweep-a0addb98.json`; its report is SWEEP.md as of 982283a3): 676
like-for-like comparisons (function x counterpart x size), ours faster in 650
and slower in 26, all on small inputs: every weighted alpha form at 10 points
against GUDHI 'fast' and 'safe' (x0.17 to x0.59) and the handle and the complex
at 30 (x0.71, x0.99); the Delaunay–Čech builders, with the Čech handle and
Pipeline, at 10 and 20 points (x0.14 to x0.60) and the handles at 50 (x0.74,
x0.78). The landscape's S/L loss (one call after a full garbage collection) did
not show in batches (x1.28 to x2.45 over its sweep). Two calls refused at 2,000
points of complete Rips (the cocycle representatives' 256 MiB working-column
bound), where ripser.py takes 8 s; they still do.

**Persistence landscapes.** `computePersistenceLandscape` was the one S/L loss
of a0addb98 (x0.86 against GUDHI at 200 pairs and 100 points;
`benchmarks/landscape/RESULTS.md` has the profile). At 10 to 200 pairs most of
a call was the boundary: one embind `push_back` per pair object and per grid
point, the result read back one element at a time; from 1,000 pairs on, the C++
loop, which at every grid point collected every pair's tent into a fresh vector
and sorted it (O(g (n + m log m)); 39.9 ms of 41.7 ms at 10,000 pairs and 1,000
points). The kernel is now `src/geom/landscape.hpp`, written from the
definition (lambda_k(t) = the k-th largest of max(0, min(t - b, d - t))): the
points sorted once (only when they are not ascending), each pair's tent laid on
its run of points (two binary searches), the k largest tents per point kept in
two arrays (k <= 2) or a descending buffer (k <= 16), and above that one sweep
of the points with an active list and `std::nth_element`. The wrapper validates
as before (same messages, same precedence, the same refusal of non-iterable
points), keeps the pairs that carry a tent in one Float64Array (flat pairs read
in place) and makes one call, `persistenceLandscapeFlat` (new module export,
added to `REQUIRED_MODULE_EXPORTS`); the module's vector export
`computePersistenceLandscape` runs the same kernel. The values are the old ones
bit for bit: each is one tent `min(fl(t - b), fl(d - t))`, and the
`(d - b) / 2` term the old loop also took into the minimum never decided one
(rounding is monotone and halving exact). The kernel alone, 10,000 pairs x
1,000 points, level 2: 46.4 -> 1.39 ms in wasm (26.9 -> 1.35 ms natively). The
same algorithm as plain TypeScript was measured too and not shipped: with no
boundary, its path without the checks was 13 to 21% faster than the whole call
up to 200 pairs (about what the checks cost), 1.2x to 1.5x slower from 1,000
pairs on, and slower on the first calls of a process, before V8 optimizes it
(120 to 155 us against 100 to 135 us at 200 pairs; the S/L protocol times those
calls). Tests: `test/landscape.test.mjs` against a recording of a0addb98 (167
calls in both diagram forms, levels 1 to 2^31 - 1, ties, unsorted and repeated
points, overflow, subnormal gaps, signed zeros; 47 refusals; 40 calls of the
vector export), `test/native/test_landscape.cpp` against the point-by-point
definition (ASan/UBSan). `test/wrapper_error_paths.test.mjs`: the landscape
allocates no embind vector any more, so with a failing module its error is the
backend's.

**Weighted alpha and Delaunay–Čech on small inputs.** The sweep found the
weighted alpha builders slower than GUDHI on small inputs, crossing over at 15
to 61 points (about 30 for the complex against GUDHI 'fast', 61 for the
handle), and the Delaunay–Čech builders (with the Čech handle and Pipeline,
which hold the same complex for points in dimension 1 to 3) at 41 to 84 points.
Profiled in wasm with function names:

- The filtration order's radix sort (`alpha_complex.hpp`) ran 16-bit passes at
  every call, zeroing and prefix-summing a 65,536-entry table per pass: about
  0.1 ms per call whatever the size, most of a 10-point call. Now insertion
  sort up to 64 keys, a sort of (key, position) up to 384, 8-bit passes below
  2^16 keys and 16-bit passes above, on the digits that vary; every branch is
  the stable sort by key, so the permutation is the same
  (`test/native/test_radix_order.cpp`, run on the old sort first).
- The Čech ball and the power sphere of a simplex (`spheres_nd.hpp`,
  `spheres.hpp`): the small linear solve specialized by size, with the pivot
  rows swapped in place of a permutation array (moving values, never changing
  one), the circumsphere by its number of points, Welzl's recursion unrolled up
  to 4 points, the alpha sweep's power spheres on a stack array instead of a
  vector per call: the same operations in the same order (`test_cech.cpp`
  compares the small and generic balls bit for bit;
  `test/native/test_power_sphere_fast.cpp` holds the former `power_sphere` and
  compares 60,000 cases). The vertices of a ball's simplex are put in
  coordinate order by insertion sort for up to 8 (a total order, so the same
  order).
- Geogram, two patches in the random-number helpers
  (`third_party/geogram_delaunay/README.md`): the BRIO shuffle of the alpha
  path seeds one engine per thread once instead of a `std::random_device` (a
  call out to JS crypto under Emscripten) and a fresh `mt19937` per call;
  `random_reset()` copies a pristine engine state instead of seeding one.
  Neither changes what a triangulation is.
- Handles: a handle of the weighted alpha, Delaunay–Čech or Čech complex puts
  its simplices in filtration order on first use (`simplices()` or
  `persistence()`), as a simplex tree sorts its filtration only when asked;
  `numSimplices` and the order's refusals (a NaN value, more than 2^32 - 1
  simplices) come at build time with the same messages
  (`filtration_order_size`).

The same simplices, value bits and orders: `test/sweep_sizes.test.mjs` against
a recording of a0addb98 (19 alpha and 15 Delaunay–Čech inputs, every form,
orders included), and the alpha, Delaunay–Čech, no-GUDHI and flat-API oracles.
The module grew from 1,577,501 to 1,596,231 bytes (gzip -9: 563,065 to
569,077): the landscape kernel and the size-specialized ball and power-sphere
code.

**After.** `results/sweep.json` (SWEEP.md, with the ratios of a0addb98 beside
them): ours faster in all 676 comparisons, none within 10%. The smallest
ratios: the Čech and Delaunay–Čech handles at 10 points against GUDHI's simplex
tree (x1.14, x1.16), the Rips handle at 2,000 points (x1.26), the alpha handle
at 10 points, `computeBettiNumbers` at 10 and 3D cubical persistence against
tcripser at 4^3 (x1.29); median x5.4 (was x5.1). In the S/L runs
(`results/sweep-and-landscape.json`, RESULTS.md, with a column for run
`no-gudhi`): faster in 172 of 172 like-for-like comparisons (was 171), none
within 10%; `computePersistenceLandscape` x2.11 at S (was x0.86) and x41.9 at L
(was x1.84), the Čech and Delaunay–Čech handles x1.45 to x1.56 (were x1.27 to
x1.41); the smallest ratio is the Rips handle at S (x1.18, code unchanged). The
exact Wasserstein distance still refuses the 5,000-pair diagrams (2^24 arcs).

### No GUDHI in the module (2026-10-05, feat/no-gudhi)

GUDHI, and the Boost headers it brings, are out of everything compiled into the
npm package. GUDHI stays where it is useful: Python gudhi 3.12 and the GUDHI
3.11 C++ headers as development-time oracles in tests, fixture generators and
benchmarks, none of them shipped. The main class keeps its name,
`GudhiPersistentCohomology`.

**What GUDHI served, and what replaced it.** The inventory of
integrate/engine-2026-10 (f99fed34), every GUDHI or Boost use it compiled:

| GUDHI / Boost piece | served | now |
|---|---|---|
| `Simplex_tree` | the k-fold, Rips-type ellipsoid, ellipsoidal Čech, wing, box, full Čech and witness complexes (built, ordered, fed to the reducer through `simplex_tree_view.hpp`, held by handles); the closure of the raw exports' simplex lists (`insert_simplex_and_subfaces`) | ellipsoid-Rips, wing and box: the Rust core's flag builder from their edges (`rust/tda-core/src/complex/flag.rs`); k-fold, ellipsoidal Čech, full Čech, witness: the Rust core's explicit-complex path, keeping a builder's own facet/coface inversions (`Monotonicity::Keep`) and lowering them for persistence (`Complex::lowered`); a handle holds a Rust complex or the alpha / Delaunay–Čech arrays; the raw exports close their list themselves (`closeSimplexList`), as `insert_simplex_and_subfaces` did |
| `Persistent_cohomology` | `getPersistentPairs`, `computePersistentBettiNumbers(+Number)`; cubical grids neither 2D nor 3D | the reducer of `src/geom/twist_persistence.hpp`, which now reports the cells of each pair and takes any cell complex; cubical grids of 1 or 4 to 16 axes run it on the Rust core's cells with the cubical boundary (`CubicalCellsView`) |
| `Bitmap_cubical_complex` | the same N-D cubical grids | the Rust core's cells (`cubical_cells`, already behind `computeCubicalComplex*`) |
| `Zigzag_persistence`, `Filtered_zigzag_persistence_with_storage` (and a `BOOST_VERSION` override) | `computeZigzagPersistence`, `computeFilteredZigzagPersistence` | the FastZigzag conversion (`src/geom/zigzag_fast.hpp`, the former opt-in `*Fast` path), now reduced by persistent cohomology; the `*Fast` twins are folded in |
| Boost (through GUDHI's headers) | everything above | nothing |
| transcriptions in `src/geom` and `rust/` | the weak witness enumeration (`Witness_complex.h`, `all_faces_in.h`, `Active_witness*.h`), farthest-point sampling (`choose_n_farthest_points.h`), the dimension-0 union-find and its pair order (`Persistent_cohomology.h`), the enclosing-ball value rule (`MEB_filtration.h`), the cubical lower-star propagation for the sign of a zero (`Bitmap_cubical_complex_base.h`) | the witness enumeration, the union-find and the cubical cell values written from their definitions: de Silva–Carlsson 2004 with Boissonnat–Guibas–Oudot 2009 (the face check still the design of `all_faces_in`), Edelsbrunner–Harer (the elder rule), and the IEEE total-order minimum (the cubical transcription was in `rust/tda-core/src/complex/cubical.rs` and is deleted); the enclosing-ball rule restated from the definition of the smallest enclosing ball with Welzl's lemma (still `MEB_filtration.h`'s rule, same arithmetic, the same values); farthest-point sampling still an edited port of `choose_n_farthest_points` with ties to the smallest index (Gonzalez 1985), its GUDHI notice restored on 2026-10-10 |
| build and CI | `GUDHI_INCLUDE_DIR` / `BOOST_INCLUDE_DIR` / `EIGEN_INCLUDE_DIR` detection, header staging and `-I`, `apt install libboost-dev`, the GUDHI 3.11.0 tarball, `gudhi_version` in `build_info.json`, GUDHI's licence text | gone; `scripts/build_ph.sh` lists every header the preprocessor reaches (`em++ -M`: 1,009 paths, all in Emscripten's sysroot, Clang's builtins, `src/geom` and Geogram) and stops on any under `gudhi/` or `boost/`; `test/package_smoke.test.mjs` checks the packed `.wasm` and sources |

Conventions kept for compatibility are not code and stay: the bitmap numbering
of cubical cells, the simplex-tree order of weighted alpha and Delaunay–Čech,
the coefficient-field limit 46337 and the messages of `Field_Zp`, and Rips
distances in GUDHI's operand order.

**What the package contains.** `dist/` (`persistent_cohomology.wasm` and its
loader, the compiled wrapper, types and Mapper, `build_info.json`, the separate
ladder engine `dist/ladder/`), `src/` (the TypeScript sources,
`src/persistent_cohomology.cpp` and `src/geom/`, which include only the C++
standard library, emscripten's `bind.h` / `val.h`, each other and Geogram),
README.md, CHANGELOG.md, LICENSE, THIRD_PARTY_LICENSES.md,
`docs/NUMERICAL_CONTRACTS.md` and Geogram's LICENSE. The wasm module is compiled
from `src/` (MIT), `third_party/geogram_delaunay` (BSD-3) and the Rust core
(`rust/`, MIT, no runtime crates). The one repository file derived from GUDHI
code, the frozen witness reference `test/native/witness_reference.hpp`, is
test-only and carries GUDHI's MIT notice itself.

**Migration.**

| before | now |
|---|---|
| `computeZigzagPersistenceFast(ops)`, `computeFilteredZigzagPersistenceFast(ops)` | `computeZigzagPersistence(ops)`, `computeFilteredZigzagPersistence(ops)`: the same barcodes (60 public methods, was 62) |
| raw `computeZigzagPersistenceFastFromFlat`, `computeFilteredZigzagPersistenceFastFromFlat` | removed |
| raw `computeZigzagPersistenceFromFlat(VectorDouble)`, `computeFilteredZigzagPersistenceFromFlat(VectorDouble)` → embind vector of bars | take the records as an array or `Float64Array`, return one `Float64Array` `[dimension, birth, death] * m` |
| zigzag input that is not a zigzag of cell complexes gave a diagram rather than an error (a boundary id never inserted was skipped, and a removed cell's id kept its mapping, so a coface could name a face no longer present) | refused with a message naming the operation: a face not in the complex, a cell inserted twice or removed while absent, a cell removed while a coface is present, a vertex with faces, an edge without two faces, a face listed twice or of the wrong dimension, a negative dimension |
| filtered zigzag values assumed monotone, not checked | values that are not monotone (some steps up, some down) or NaN are refused; non-increasing values still give swapped endpoints |
| zigzag bars in GUDHI's order | the same bars in the engine's order (compare them as sets) |
| `computeKFoldCoverComplex`, `computeEllipsoidRipsComplex`, `computeEllipsoidCechComplex`, `computeWingComplex`, `computeBoxFiltration`, `computeCechComplex`, `computeEuclideanWitnessComplex` (and, where they have them, their Pipelines' `complex` and Handles' `simplices()`) in the simplex-tree order | the same simplices and value bits in the documented order (value with -0 = +0, dimension, colex of the decreasing vertex lists), as the Rips builders and `computePersistence` |
| pairs of dimension 0 in the order of GUDHI's union-find (essential classes in an `unordered_map`'s order) | every dimension in the documented order: finite pairs by death simplex, then essential classes by birth simplex; the multiset of pairs is unchanged |
| `getPersistentPairs`: GUDHI's pairing | the pairing of the documented index filtration (the elder rule in dimension 0): the same diagram; on tied values the pair can name another, equally valued simplex (12 of the 144 listings of `test/fixtures/python_pairs.json`, cases 12 and 13 in every field) |
| `getPersistentPairs`, `computePersistentBettiNumbers(+Number)` | the same values; a NaN value and a simplex of more than 24 vertices are refused (the closure lists every face) |
| `computeCubicalPersistence` on 1D or 4D+ grids: GUDHI's bitmap, any number of axes | the same diagrams in the documented order; more than 16 axes refused (3^17 cells at the least) |
| a cubical cell whose smallest top cells carry both -0 and +0: the sign GUDHI's propagation left (the first such coface it visited) | -0 (the minimum in the IEEE total order, as the 2D/3D engines order pixels); `computeCubicalComplex*` and N-D persistence, on grids holding both signs of zero only |
| witness landmarks: on an exact tie, GUDHI's slot order | the smallest index (the greedy permutation); the same landmarks without exact ties; on grids and repeated points the complex can differ (8 of 42 recorded cases, 6 of them the same points in another order) |
| refusal of an explicit complex that is not closed: "... (list every face; GUDHI's insert_simplex_and_subfaces added missing faces, this does not)" | "... (list every face: missing faces are not added)" |
| initialization failure: "Failed to initialize GUDHI Comprehensive module: ..." | "Failed to initialize the tda-wasm module: ..." |
| the Emscripten factory `createGudhiPersistentCohomologyModule` (`dist/persistent_cohomology.mjs`) | `createTdaWasmModule` |
| `dist/build_info.json` `gudhi_version` | no such field; `sources` names what the module is built from |
| build: GUDHI headers required, Boost and Eigen detected | none needed; `GUDHI_INCLUDE_DIR`, `BOOST_INCLUDE_DIR`, `EIGEN_INCLUDE_DIR` are ignored |
| `src/geom/simplex_tree_view.hpp` (shipped in `src/`) | removed |

**Checked.** Before anything changed, `test/fixtures/no_gudhi/oracle.json` was
recorded from the integration build (wasm sha256 d377975a44ce) through the
public API: 48 builder cases (complex sets with value bits, extras, two-call /
Pipeline / Handle diagrams per field 2, 3, 5, 11, 46337, handle life cycles,
refusals), 9 explicit complexes, 35 simplex lists for the raw exports, 17
cubical grids of 1 to 6 axes, 9 zigzags and their refusals.
`test/no_gudhi.test.mjs` (129 tests, 2,160 checks) compares this build with it;
every difference above is checked against an independent reference rather than
waved through: the recording read with -0 as +0 where an input holds both signs
(5 diagrams), the definition's witness complex by brute force and the plain
column reduction's diagrams where the landmarks part (`witness_grid_ties`), the
plain column reduction for every raw pairing (150 of 150 are the recorded
GUDHI pairing there). The suites that pinned GUDHI's orders compare what is
meant to stay: `engine_routing` (re-sorted complexes, multisets),
`alpha_oracle` (multiset digests added from the integration build),
`flat_api` (every cubical value bit against the definition, the two
signed-zero grids against the recording with -0 read as +0), `witness_voc`
(40 cases against a brute force of the definition; the 8 tie cases against the
definition on both landmark rules), `exact_simplex_pairs`,
`delaunay_cech`, `rips_representatives`, `ladder`. Natively, the GUDHI-oracle
tests (`test_tree_persistence.cpp`, `test_alpha_persistence.cpp`,
`test_cubical_axes.cpp`) still run where GUDHI is installed, and
`test_sampling.cpp`, `test_witness*.cpp` and `test_zigzag_fast.cpp` check the
rewrites.

No GUDHI or Boost header is reachable from the wasm build: the build runs with
no include directory but the sources', lists every header the two translation
units reach (`em++ -M`: 1,009 paths, 969 in Emscripten's sysroot, 21 Clang
builtins, the 17 of `src/geom` and Geogram's, spelled two ways) and stops on a
`gudhi/` or `boost/` one (a probe including `<boost/version.hpp>` fails to
compile without `-I`, and is caught with it). The new binary holds no `gudhi`
or `boost` string in any case (the integration build held 72 `gudhi_wasm`
names, 12 `Gudhi` symbols, 27 Boost names and 4 `gudhi/include` paths). The
module is 1,577,501 bytes (1,699,409 before; gzip -9 563,065
against 609,918).

**Zigzag.** The 19 filtrations of `benchmarks/benchmark_zigzag.mjs` (up to
589,528 operations), timed through the public methods on the build before and
after (`benchmarks/no_gudhi/`, `docs/ZIGZAG_BACKEND.md` §6): faster than
GUDHI's engine on every case, 3.5x to 16.6x (filtered) and 5.4x to 16.6x
(index), 7.2 s to 0.79 s on the largest; faster than the removed `*Fast` path
on every case (1.2x to 86x), including the sliding windows where it was up to
5.8x slower than GUDHI. The same 76 barcodes. The cohomology reduction is what
removed that regression (the experiment §5.7 of that document had named).

**Čech and Delaunay–Čech handles.** The two losses of the integrated run,
`buildCechComplexHandle` and `buildDelaunayCechComplexHandle` at 200 points
against GUDHI's `DelaunayCechComplex(...).create_simplex_tree` (x0.78, x0.81),
never involved GUDHI's tree: most of their time was the enclosing-ball code,
whose every Welzl step allocated vectors. `src/geom/spheres_nd.hpp` now runs the
same algorithm on the stack for dimensions 1 to 3 (`min_enclosing_ball_small`,
operation for operation, so every value is the same bit for bit; compared on
34,406 point sets and supports in `test/native/test_cech.cpp`, the rare
branches included). The handle at 200 points takes 1.49 ms instead of 2.33; the
module grows by 14,089 bytes (1,577,501 bytes).

**Against Python.** `benchmarks/python_comparison` was re-run on this build: run
`no-gudhi`, in `results/no-gudhi.json`; `RESULTS.md` has a column for the
previous run, `integrated`. Same input files, same protocol.

- 172 like-for-like comparisons (176 before: the four `*Fast` zigzag rows are
  gone with the methods): ours is faster in 171, slower in 1, within 10% in 0.
  `integrated` had 170 faster, 2 slower, 4 within 10%.
- The two losses of `integrated` are wins: `buildCechComplexHandle` x1.28 and
  `buildDelaunayCechComplexHandle` x1.27 at 200 points (x0.78, x0.81 before),
  x1.40 and x1.41 at 2,000.
- The one loss is `computePersistenceLandscape` at 200 pairs against GUDHI's
  `Landscape`: x0.86 (0.336 against 0.288 ms). The landscape code did not
  change; re-run back to back, the build before takes 0.36 to 0.51 ms there
  and this one 0.38 to 0.40, against GUDHI's 0.27 to 0.28 (`integrated` showed
  x1.22 because GUDHI's side ran under load then).
- Our own medians against `integrated`: 139 implementations x sizes compared,
  none more than 10% slower except the Rips-persistence group at 2,000 points
  (141 to 162 ms, 13%). That group ran during a load spike (load 6.6 to 13.6)
  that slowed the Python side by 33%; re-run twice on each build back to back,
  137.5 / 137.7 ms before and 136.8 / 137.4 ms after. The Rust core's Rips code
  did not change.
- Zigzag against Dionysus 2: x243 and x439 (index), x264 and x444 (filtered);
  before, x27 and x52 (index), x27 and x54 (filtered).
- Failed by design, as before: the exact Wasserstein distance at 5,000 pairs a
  side (more than 2^24 arcs). All 23 disagreements fall under the three
  entries investigated before.

**Without a Python case.** The functions this harness cannot time, before
against after in one Node process, runs alternating (`benchmarks/no_gudhi/`,
`RESULTS.md`): the ellipsoid (Rips-type and Čech), wing and box complexes,
Pipelines and Handles, cubical grids of 1, 4 and 5 axes, the 4D Čech complex,
`getPersistentPairs` and `computePersistentBettiNumbers`. 37 cases; the outputs
are equal (complex sets with value bits, diagram multisets with value bits,
handle sizes); none is slower by more than 10%. The complexes are 1.07x to
1.77x faster, the pipelines 1.14x to 2.01x (the reducer on the Rust complex
instead of the tree), N-D cubical persistence 2.0x to 5.3x, the raw exports
1.2x to 1.6x. The handles time the build alone: the box handles are 1.17x and
1.52x faster (the flag builder), the others build the same complex in about the
same time, 0.96x to 1.09x; the three closest, re-run four more times, gave
0.97x to 1.05x.

**Gates on the final state, all passing:**

- `test/native/run.sh`: 292 tests in 22 binaries, the three GUDHI-oracle
  binaries included (run here, where GUDHI 3.11.0's headers are installed).
- `npm ci` (`CYPRESS_INSTALL_BINARY=0`), `npm run build` (the header check
  included), `build:ts`, `typecheck`, `npm test`: 1,562 tests in 62 suites.
- `docs:api:check`: 60 methods.
- `rust/`: fmt, clippy `-D warnings`, 82 tests. `npm run test:ladder:rust`: 57
  tests.
- The module: 1,577,501 bytes, sha256 3e15272b4a5d (the build every
  measurement above used).

### Integration: the 2026-10 engine branches on one typed-array API (2026-10-05)

`integrate/engine-2026-10` is `feat/flat-api` (9032eed9) with `feat/delaunay-cech`
(2580d33a), `feat/witness-voc` (b22b7dd2), `feat/rust-representatives` (b1f79e0a,
then f0031241), `bench/python-comparison` (678877aa) and `bench/ladder-commutazzio`
merged into it, one merge commit each (the commits of `bench/ladder-commutazzio`
and its merge were removed from history in the 2026-10-10 rewrite). The sections
below this one describe each branch as it was written before the merge. Where
their migration notes disagree with the table in this section, this section is
right: the shapes they give for the Čech, witness, volume-optimal-cycle and
representative methods were intermediate.

**One API.** The methods the flat API left to other branches follow its
conventions now. Typed arrays are the result, each X and its `XFlat` twin are one
method, and `materialize()` builds objects on request.

- `computeCechComplex`, `computeDelaunayCechComplex` and `computeEllipsoidCechComplex`
  return `{ vertices, offsets, filtrations }`. Their `*Flat` twins are merged into
  them: 62 public methods.
- `computeEuclideanWitnessComplex` returns the typed arrays themselves. Before, it
  returned them in `.flat`, with a lazy `.simplices`.
- `computeVolumeOptimalCycle` and `computeVolumeOptimalCyclesMergeTree` take a
  complex as typed arrays, the same way `computePersistence` does. A `Simplex[]`
  goes through `flatten()`. They return `VolumeOptimalCycles`: births, deaths,
  found, and CSR volume, boundary and cycle-vertex arrays. `materialize()` gives
  the `VolumeOptimalCycleResult[]`.
- `computeRipsPersistenceWithRepresentatives(+FromDistanceMatrix)` return
  `RipsRepresentatives`: kind, pairs (Float64Array), pairIndex, simplexOffsets,
  vertexOffsets, vertices and coefficients. `vertices` is an Int32Array of the same
  point indices; it was a Uint32Array, and every other vertex array of the API is
  an Int32Array. `materialize(result)` gives the representatives,
  `materialize(result.pairs)` the pairs.
- Nothing returns the object types any more, so these are removed:
  `AlphaComplexResult`, `PersistenceResult`, `FlatRipsRepresentatives`,
  `RipsRepresentativesResult` (now `RipsRepresentatives`), `VolumeOptimalCycleInput`,
  and the flat API's deprecated aliases `LazyComplexResult` and
  `PipelineFlatResult`. The raw exports `computeCechComplex`,
  `computeDelaunayCechComplex` and `computeEllipsoidCechComplex` (embind vectors)
  are removed too. `computeWeightedAlphaComplex3D` stays for the bundled demos.

**Nothing regressed.**

- Every oracle passes on the merged build:
  - `test/engine_routing.test.mjs`: 119 tests, 1,893 checks.
  - `test/alpha_oracle.test.mjs`: 48 tests, 755 digests.
  - `test/flat_api.test.mjs`: 142 tests, 5.99 million simplices, 249 diagrams.
  - `test/delaunay_cech.test.mjs`: 29 tests, 3,408 checks.
  - `test/witness_voc.test.mjs`: 61 tests, 592 checks.
  - `test/rips_representatives.test.mjs`: 97 tests; 2,816 cycles and 2,915
    cocycles checked against the input.
  - `test/ladder.test.mjs`: 11 tests.
  - The native `src/geom` suite against its CGAL-recorded fixtures: 288 tests in
    22 binaries.
- The API step changed shapes only. `benchmarks/integration/compare_api_step.mjs`
  runs the build before it (08fdb7d9) and the build after it on 341 inputs.
  1,489 arrays (2.87 million values) are equal bit for bit, every object of the old
  result is deep-equal to `materialize()` of the new one, and 27 refusals have the
  same message.
- Where an oracle test asserted an old shape, its calls were moved and its expected
  values were not touched. Two semantic conflicts needed more than a call change:
  - The flat API's oracle pins the old Čech value bits, which feat/delaunay-cech
    changed on purpose (one radius per shared ball). The Čech cases are checked
    the way feat/delaunay-cech checks the same recording: counts and H0 as
    recorded, and the Pipeline / Handle against the full complex's diagram below
    `maxSimplexDimension`.
  - `test/python_oracles.test.mjs` had swapped `computePersistence` of the Čech
    complex for `computeCechPipeline`. Since feat/delaunay-cech, the Pipeline
    computes on the Delaunay–Čech complex, so the test now closes the full complex
    the way `insert_simplex_and_subfaces` did instead.
- Gates on the final state, all passing:
  - `test/native/run.sh`: 288 tests in 22 binaries.
  - `npm ci`, `npm run build`, `build:ts`, `typecheck`, and `npm test` (1,431
    tests).
  - `docs:api:check`: 62 methods.
  - `rust/`: fmt, clippy -D warnings, 76 tests.
  - `npm run test:ladder:rust`: 57 tests.
- The module is 1,699,409 bytes (1,700,987 before the API step).

**Against Python.** `benchmarks/python_comparison` was re-run on this build: run
`integrated`, in `results/integrated.json`. Its `RESULTS.md` has a column for the
previous run, `engine-routing` (07d79435). The input files are the same byte for
byte, and the protocol is unchanged.

- 176 like-for-like comparisons: ours is faster in 170, slower in 2 and within
  10% in 4. `engine-routing` made 148: 115 faster, 27 slower, 6 within 10%.
- Of the 27 earlier losses, 26 are wins now. The other is `computeCechPipeline`
  at 200 points, within 10% now (x1.07; it was x0.03).
- The two losses are `buildCechComplexHandle` and
  `buildDelaunayCechComplexHandle` against GUDHI's
  `DelaunayCechComplex(...).create_simplex_tree(...)` at 200 points: x0.78 and
  x0.81 (2.65 and 2.58 ms against 2.08 ms). Both hold the Delaunay–Čech complex,
  so both count as like-for-like now. Before, `buildCechComplexHandle` held the
  full Čech complex and was timed for reference only.
- Within 10%: the same two handles at 2,000 points (x0.99 and x1.00), and
  `computeCechPipeline` and `computeDelaunayCechPipeline` at 200 points (x1.07
  and x1.10).
- Timed but not counted: `computeCechComplex` (the full Čech complex) against
  GUDHI's Delaunay–Čech complex, x0.02 to x0.09. These are different complexes:
  53,606 against 3,239 simplices at 200 points.
- One call fails by design: the exact Wasserstein distance at 5,000 pairs a
  side needs more than 2^24 arcs.
- All 23 disagreements fall under the three entries investigated before: alpha
  values of near-degenerate hull simplices, GUDHI 'safe' at 100,000 points, and
  the k-fold vertex radii.

**Migration from `main` (0.2.0, 183d79fe).** Every method that was removed or
renamed, and every result shape that changed. The objects are what `materialize()`
returns.

| `main` | now |
|---|---|
| `computeRipsComplex(points, d, r, k)`, `computeRipsComplexFromDistanceMatrix(D, n, r, k)`, `computeWeightedAlphaComplex(points)`, `computeCechComplex(points, d, r, k)`, `computeEllipsoidRipsComplex(...)`, `computeEllipsoidCechComplex(...)`, `computeWingComplex(...)`, `computeEuclideanWitnessComplex(...)` returning `{ simplices, vertices, dimension, dimensionCounts }` (`AlphaComplexResult`) | the same call returns `{ vertices: Int32Array, offsets: Uint32Array, filtrations: Float64Array }` (`ComplexResult`; simplex i is `vertices[offsets[i] .. offsets[i + 1])`, ids decreasing). `materialize(complex)` gives the `Simplex[]`, `flatComplexStats(complex)` gives `{ vertices, dimension, dimensionCounts }`. The point arguments take a plain array or a Float64Array (Rips, Čech, Delaunay–Čech, witness, k-fold); `computeWeightedAlphaComplex` takes `Point3D[]` or a Float64Array `[x, y, z, weight] * n` |
| `computeKFoldCoverComplex(...)`, `computeBoxFiltration(...)` (`KFoldCoverResult`, `BoxFiltrationResult` with `simplices`) | the typed arrays plus the same extras as plain fields (k-fold `mosaicVertices`, `diagnostics`; box `numSteps`, `stepSize`, `alpha`, `maxBirthStep`, `numEdges`, `diagnostics`, opt-in `boxes`) |
| `computeRipsComplexManual`, `computeRipsComplexFromDistanceMatrixManual` | `computeRipsComplex`, `computeRipsComplexFromDistanceMatrix` (the same complex on a symmetric matrix; the Manual pair read the upper triangle) |
| `computeRipsComplexPersistence(points, d, r, k, p)` → `{ complex, persistence }` | `computeRipsPipeline(points, d, r, k, p, { withSimplices: true })` → `{ pairs, complex, extras }`, or `computeRipsPersistence(points, d, k - 1, r, p)` for the diagram alone (without the never-dying H_k classes of the truncated complex) |
| `computeAlphaComplexPersistence(points, p)` | `computeWeightedAlphaPipeline(points, undefined, p, { withSimplices: true })` |
| `computeRipsPersistenceRipser(points, d, maxDim, threshold?, modulus?)`, `computeRipsPersistenceRipserFromDistanceMatrix(...)` (vendored Ripser, float32) | `computeRipsPersistence(...)`, `computeRipsPersistenceFromDistanceMatrix(...)`: the Rust core, doubles, a Float64Array |
| `computeRipsPersistenceRipserWithRepresentatives(points, d, maxDim, threshold, modulus, representativeDims)` and `...FromDistanceMatrix` → `{ pairs, representatives: RipserRepresentativeCycle[] }` | `computeRipsPersistenceWithRepresentatives(points, d, maxDim, threshold, modulus, { kind: 'cycles', dimensions: representativeDims })` and `...FromDistanceMatrix` (1 point / a 1 x 1 matrix accepted; modulus up to 46337) → `RipsRepresentatives`. `materialize(result)` gives `RipsRepresentative[]` (the old fields plus `pairIndex`; representatives in pair order, simplices in filtration order, an H0 cycle is the death edge's two ends) and `materialize(result.pairs)` the pairs. `{ kind: 'cocycles' }` returns cocycles, essential pairs included |
| `computePersistence(simplices: Simplex[], p)` → `{ pairs, dimension, pairsByDimension, essentialCount }` (`PersistenceResult`) | `computePersistence(complex, p)` → Float64Array `[dimension, birth, death] * m`. The complex is a builder's result as it comes, or `flatten(simplices)`. It must be closed (every face listed) and monotone (no face above a coface); otherwise it is refused, where `insert_simplex_and_subfaces` used to fill and lower it silently. For a full Čech complex with one-ulp inversions, use `computeCechPipeline`. Pair order: per dimension, finite pairs by death simplex, then the essential ones |
| `computeBettiNumbers(simplices, t, p)` → `{ filtration, betti }` (`BettiNumbers`) | `computeBettiNumbers(complex, t, p)` → Uint32Array |
| `computeBettiCurve(simplices, grid, p)` → `number[][]`, one vector per grid value | `computeBettiCurve(complex, grid, p)` → `Uint32Array[]`, one curve per dimension (`[d][i]`) |
| `computeCubicalPersistence(dims, data, p)`, `computeCubicalPersistence2D(img, w, h, p)`, `computeCubicalPersistenceFromVertices2D(...)` → `PersistenceResult` | → Float64Array. `computeCubicalPersistence2D` has no field argument (its diagram does not depend on the field); 2D and 3D grids run the Rust core |
| `computeCubicalComplex(dims, data)`, `...2D`, `...3D` → `{ simplices, dimensions, totalCells, ... }` (`CubicalComplexResult`) | → `{ shape, cells: Uint32Array, dimensions: Uint8Array, filtrations: Float64Array }` (`CubicalCells`). `shape` is the old `dimensions` (the grid extents); `dimensions[i]` is now cell i's dimension; `cells[i]` is the old `simplices[i].vertices[0]` |
| `computeBottleneckDistance(a, b, epsilon?)`, `...ForDimension(a, b, d, epsilon?)` | `computeBottleneckDistance(a, b)`, `...ForDimension(a, b, d)`: exact (Rust core), no `epsilon` |
| `computeWassersteinDistance(a, b, q)`, `...ForDimension` (Hera, 1%) | the same calls, exact (network simplex). They refuse more than 2^24 arcs (4,095 points a side); `*Greedy` is unchanged |
| distances, `computePersistenceLandscape`, `computePersistenceImage` take `PersistencePair[]` | they also take a Float64Array of pairs |
| `computeVolumeOptimalCycle(simplices: Simplex[], n, b, d)` → `VolumeOptimalCycleResult` | `computeVolumeOptimalCycle(complex, n, b, d)` → `VolumeOptimalCycles` (one result); `materialize(result)[0]` is the old object. The complex is a builder's result as it comes (`computeWeightedAlphaComplex(points)`) or `flatten(simplices)` |
| `computeVolumeOptimalCyclesMergeTree(simplices, n)` → `VolumeOptimalCycleResult[]` | `computeVolumeOptimalCyclesMergeTree(complex, n)` → `VolumeOptimalCycles`; `materialize(result)` is the old array |
| types `AlphaComplexResult`, `PersistenceResult`, `BettiNumbers`, `CubicalComplexResult`, `RipserRepresentativeCycle`, `RipserRepresentativesResult` | `ComplexResult` / `FlatSimplices` (+ `flatComplexStats`), a Float64Array of pairs (`PersistencePair[]` from `materialize`), `Uint32Array`, `CubicalCells`, `RipsRepresentative`, `RipsRepresentatives` |
| raw module exports `computeRipsComplex`, `computeRipsComplexFromDistanceMatrix`, the two `...Manual`, `computeKFoldCoverComplex`, `computeEllipsoidRipsComplex`, `computeEllipsoidCechComplex`, `computeWingComplex`, `computeBoxFiltration`, `computeCechComplex`, `computeEuclideanWitnessComplex`, `computeCubicalComplex(2D/3D)`, `computeCubicalPersistence(2D, FromVertices2D)`, `computePersistence`, `computeBettiNumbers`, `computeBettiCurve`, `computeBottleneckDistance(ForDimension)`, `computeWassersteinDistance(ForDimension)`, `computeVolumeOptimalCycle(s)`, the four `computeRipsPersistenceRipser*`, and the embind classes `VolumeOptimalCycleResult`, `KFoldCoverData`, `BoxFiltrationData` | `ripsComplexFlat`, `ripsComplexFromMatrixFlat`, `kFoldCoverComplexFlat`, `ellipsoidRipsComplexFlat`, `ellipsoidCechComplexFlat`, `wingComplexFlat`, `boxFiltrationFlat`, `cechComplexFlat`, `delaunayCechComplexFlat`, `euclideanWitnessComplexFlat`, `cubicalComplexFlat`, `cubicalPersistenceFlat`, `cubicalVertexPersistenceFlat`, `persistenceFlat`, `bettiNumbersFlat`, `bettiCurveFlat`, `bottleneckDistanceFlat`, `wassersteinDistanceFlat`, `volumeOptimalCycleFlat`, `volumeOptimalCyclesFlat`, `ripsPersistenceFlat`, `ripsPersistenceFromDistanceMatrixFlat`, `ripsRepresentativesFlat`, `ripsRepresentativesFromDistanceMatrixFlat`, and the `*Pipeline` / `*Handle` exports (typed arrays in and out). `computeWeightedAlphaComplex3D` is unchanged |
| unreleased only (`feat/flat-abi` to `feat/engine-routing`): `computeRipsComplexFlat`, `computeWeightedAlphaComplexFlat`, `computeKFoldCoverComplexFlat`, `computeEllipsoidRipsComplexFlat`, `computeEllipsoidCechComplexFlat`, `computeWingComplexFlat`, `computeBoxFiltrationFlat`, `computeCechComplexFlat`, `computeDelaunayCechComplexFlat`, `computePersistenceFlat`, `computeCubicalPersistenceFlat`, `computeCubicalPersistenceFromVertices2DFlat`; `.flat`, `.flatPairs`, `.flatRepresentatives`; Pipelines returning `{ complex, extras, persistence }` | the method without `Flat` (its arrays are the result); the result itself; `.pairs`; the result itself; Pipelines return `{ pairs, complex, extras }` and `ComplexHandle.persistence()` returns a Float64Array |

New since `main`, with no predecessor:
- `computeDelaunayCechComplex` and the `*Pipeline` / `build*Handle` forms of every
  simplicial builder (`complexHandleCount` for leak checks).
- `materialize`, `flatten`, `flatComplexStats` and `simplexVertices`.
- `computeCechPipeline` / `buildCechComplexHandle` compute on the Delaunay–Čech
  complex for points in dimension 1 to 3. The diagram is the Čech diagram below
  `maxSimplexDimension`, without the truncation classes.

**What downstream code has to change.** Collected from code that used the
previous API, on 2026-10-05.

- Builder results are typed arrays. Code that read `.simplices` or
  `.dimension` uses `materialize(complex)` or `flatComplexStats(complex)`; the
  box and k-fold extras are unchanged fields.
- `computePersistence(simplices)` becomes `computePersistence(complex)`, then
  `materialize()` where `PersistencePair[]` is needed. A hand-built
  `Simplex[]` goes through `computePersistence(flatten(list), p)`, and the list
  must be closed and monotone or it is refused.
- `computeBettiNumbers` returns a Uint32Array and `computeCubicalPersistence*`
  return a Float64Array (`result.pairs` becomes `materialize(result)`).
- Pipelines: read `pairs` and `complex` instead of `persistence` and
  `complex.simplices`. Code written against the unreleased `*Flat` methods,
  `.complex.flat` or `.persistence.flatPairs` drops the `Flat` suffix and reads
  `.complex` and `.pairs`.
- The types `AlphaComplexResult`, `BettiNumbers` and `PersistenceResult` no
  longer exist: define them locally or move to the typed forms (table above).
- `computeRipsComplexPersistence(points, dim, maxEdge, min(maxH + 1, 3), 2)` is
  removed. `materialize(gudhi.computeRipsPersistence(points, dim,
  Math.min(maxH, 2), maxEdge, 2))` gives the `{ dimension, birth, death }`
  pairs that `result.persistence.pairs` held, without the never-dying top
  classes of the truncated complex. `computeAlphaComplexPersistence` is
  removed: use `computeWeightedAlphaPipeline(..., { withSimplices: true })`.
- Representatives: `computeRipsPersistenceRipserWithRepresentatives*(..., 2,
  threshold, 2, [1, 2])` becomes `computeRipsPersistenceWithRepresentatives*(...,
  2, threshold, 2, { kind: 'cycles', dimensions: [1, 2] })`;
  `rips.representatives` becomes `materialize(rips)` (the same `dimension`,
  `birth`, `death` and `simplices`, now in pair order with simplices in
  filtration order), and `rips.pairs` becomes `materialize(rips.pairs)`.
- `computeVolumeOptimalCyclesMergeTree(alpha.simplices, 3)` becomes
  `materialize(computeVolumeOptimalCyclesMergeTree(alpha, 3))`.
- A worker can post the three typed arrays and the Float64Array back as
  transferables.
- Rebuild everything that bundles the wrapper or copies the `.wasm` (worker
  bundles, Storybook builds, copies under `public/`, vendored copies): an old
  wrapper does not match the new module. The new binary is about 1.70 MB, and
  any recorded hash of `dist/` changes.
- Test mocks and hand-built persistence objects need the new shapes.

### Typed arrays as the primary API; Rips, cubical and explicit complexes without GUDHI's simplex tree (2026-10-05)

Breaking, by decision (no backward compatibility for this release): result
shapes, removed methods, input semantics of the explicit-complex functions
and the order of simplices and pairs change as listed below. Every new result
was checked first against an oracle recorded from the object API it replaces
(`test/fixtures/flat_api/`, recorded from a build of `feat/engine-routing` at
07d79435, wasm sha256 3d0f2b40f61b; `test/flat_api.test.mjs`).

**1. Typed arrays are the primary form.**

- Builders return the complex as typed arrays:
  `{ vertices: Int32Array, offsets: Uint32Array, filtrations: Float64Array }`
  (CSR: simplex i is `vertices[offsets[i] .. offsets[i + 1])`, vertex ids
  decreasing; `FlatSimplices`), plus the builder's extras as plain fields
  (k-fold `mosaicVertices` and `diagnostics`; box `numSteps`, `stepSize`,
  `alpha`, `maxBirthStep`, `numEdges`, `diagnostics`, opt-in `boxes`). This is
  `computeRipsComplex`, `computeRipsComplexFromDistanceMatrix`,
  `computeWeightedAlphaComplex`, `computeKFoldCoverComplex`,
  `computeEllipsoidRipsComplex`, `computeWingComplex` and
  `computeBoxFiltration`.
- Each of those merged with its `*Flat` twin (`computeRipsComplexFlat`,
  `computeWeightedAlphaComplexFlat`, `computeKFoldCoverComplexFlat`,
  `computeEllipsoidRipsComplexFlat`, `computeWingComplexFlat`,
  `computeBoxFiltrationFlat`: removed; the twin's arrays are the result), and
  `computePersistenceFlat` merged into `computePersistence`. 68 public methods
  become 61.
- Every persistence method returns its pairs as one `Float64Array`
  `[dimension, birth, death] * m`: `computePersistence`,
  `computeRipsPersistence(+FromDistanceMatrix)`,
  `computeCubicalPersistence(+2D, FromVertices2D)`, the Pipelines
  (`{ pairs, complex, extras }`, was `{ complex, extras, persistence }`) and
  `ComplexHandle.persistence()`. `ComplexHandle.simplices()` returns the typed
  arrays.
- The functions that take a complex (`computePersistence`,
  `computeBettiNumbers`, `computeBettiCurve`) take those arrays (or the same as
  number arrays, checked and converted). The distances, the landscape and the
  image take a Float64Array of pairs or `PersistencePair[]`.
  `computeWeightedAlphaComplex` (and its Pipeline and Handle) take `Point3D[]`
  or a Float64Array `[x, y, z, weight] * n`.
- `materialize(complex)` / `materialize(pairs)` build `Simplex[]` /
  `PersistencePair[]` on request; `flatten(simplices)` turns a `Simplex[]` into
  a complex (refusing ids that are not 32-bit integers); `flatComplexStats`
  counts vertices and simplices per dimension.
- `computeCubicalComplex(2D/3D)` return `{ shape, cells: Uint32Array,
  dimensions: Uint8Array, filtrations: Float64Array }` (`CubicalCells`):
  `shape` is the old `dimensions` (grid extents), `dimensions` the per-cell
  dimension, `cells[i]` the old `simplices[i].vertices[0]` (GUDHI's bitmap
  position).
- Not merged, because another branch owns them: the Čech and ellipsoidal
  Čech builders and the witness builder still return `{ simplices }` objects
  (their `*Flat` / Pipeline / Handle forms return the new shapes), the
  volume-optimal-cycle methods still take a `Simplex[]`, and the Ripser
  representative methods still return objects.

**2. Built without GUDHI's simplex tree** (`rust/tda-core/src/complex`, linked
into the module; the C++ entry points read the Rust arrays through views).

- Rips complexes (points and distance matrix, and their Pipeline and
  Handle): clique enumeration over a sorted lower-neighbour graph, values
  carried as ranks so the final sort by value is a counting sort. Same SET of
  simplices and every value bit as GUDHI's `Rips_complex` (107 complexes, up
  to 679,120 simplices, 6.0 million simplices compared per test run). The
  Pipeline and Handle feed the Rust complex to the reducer directly; a Handle
  holds the enumeration and computes the order and facets on first use.
- Cubical complexes: pixels sorted once, each claims the cells of its closure;
  GUDHI's cells, values and order exactly (28 grids, 1D to 5D), the sign of a
  zero included (a transcription of GUDHI's `impose_lower_star_filtration`
  decides it when a grid holds both signs).
- Explicit complexes (`computePersistence`, `computeBettiNumbers`,
  `computeBettiCurve`): validated, ordered and given their facets by the Rust
  core, reduced by `src/geom/twist_persistence.hpp`. The other builders (k-fold,
  ellipsoid, wing, box, Čech) still order their output with GUDHI's tree.

**The simplex order.** The Rips builders and the functions that take a
complex use one documented order, a filtration order: by value (-0 equal to
+0), then by dimension, then by colex order of the vertex ids (largest vertex
first, then the next largest; GUDHI's reverse lexicographic order within one
dimension). Vertex ids of a simplex are listed decreasing. The order depends
on the complex only, so `computePersistence` returns the same Float64Array for
any listing of the same complex. Weighted alpha and the tree-based builders
keep GUDHI's order (value, then reverse lexicographic across dimensions);
cubical cells keep GUDHI's bitmap order (value, dimension, position).

**3. Explicit-complex input semantics (behaviour change).** `computePersistence`
and the Betti functions take a closed (every face listed, vertices included),
monotone (no face above a coface) complex in which no simplex is listed twice,
no simplex lists a vertex twice, none is empty and no value is NaN; anything
else is refused with a message naming the simplex (and the missing face, or
both values). They used to read the list as GUDHI's
`insert_simplex_and_subfaces` does (missing faces implied, a face lowered to
its smallest coface, repeats merged, empty simplices skipped, silently). On
every closed monotone complex the diagram is the old one, every bit (249
diagrams over fields 2 to 46337 per run). The Čech builder's output carries
one-ulp facet/coface inversions and is now refused: use `computeCechPipeline`
(which lowers them as before). Vertex ids are any 32-bit integers; -1 (GUDHI's
null vertex, refused since the routing) is an ordinary id again.

**4. Betti numbers and curves from one persistence computation.**
`computeBettiNumbers` reduces only the prefix of the documented order valued
`<= t` and counts the essential classes: a `Uint32Array` (length = top
dimension of that subcomplex + 1). `computeBettiCurve` reduces the whole
complex once and reads each dimension's curve off its sorted births and deaths
by binary search, O((pairs + grid) log pairs): one `Uint32Array` per dimension
(was one vector per grid value). Same values on every oracle case (1,344
numbers, 76 curves per run).

**5. Weighted alpha:** `computeWeightedAlphaComplex` returns the arrays the
removed `computeWeightedAlphaComplexFlat` returned, order included (ordered
digests of `test/alpha_oracle.test.mjs` unchanged); no object is built.

**Other behaviour changes, all documented in WASM_HONESTY.md:**

- Pair order of `computePersistence` and of the Rips Pipeline / Handle: per
  dimension, finite pairs by death simplex then essential classes, in the
  documented order (was GUDHI's order). Multisets unchanged.
- Rips builders: one point and a 1 x 1 matrix now give a single vertex
  (refused before); a NaN threshold and a fractional simplex-dimension cap are
  refused (NaN built the vertices only; embind truncated the cap); negative
  matrix entries are refused (GUDHI took them, and such an edge came before
  its vertices); a `-0` matrix entry is read as `+0`; complexes above 2^25
  simplices are refused as `input too large` before anything is built (the
  simplex tree used to grow until wasm memory ran out).
- A list made only of empty simplices used to give an empty diagram and empty
  Betti curves; it is an empty complex now, refused like an empty list.
- Low-level module exports removed with the object methods:
  `computeRipsComplex`, `computeRipsComplexFromDistanceMatrix`,
  `computeKFoldCoverComplex`, `computeEllipsoidRipsComplex`,
  `computeWingComplex`, `computeBoxFiltration`, `computeCubicalComplex(2D/3D)`,
  `computePersistence`, `computeBettiNumbers`, `computeBettiCurve`; new:
  `ripsComplexFromMatrixFlat`, `bettiNumbersFlat`, `bettiCurveFlat`,
  `cubicalComplexFlat` (and `ripsComplexFlat` / `persistenceFlat` now run the
  Rust core). `computeWeightedAlphaComplex3D` (an embind vector of objects)
  stays, for the bundled demos that call the raw module
  (`alpha-complex-demo`, `demos/*.html`, `examples/web`).
- Types removed: `BettiNumbers`, `CubicalComplexResult`; `LazyComplexResult`
  is kept as a deprecated alias of `ComplexResult` (the Čech methods'
  declarations use it), `PipelineFlatResult` likewise of `PipelineResult`;
  `KFoldCoverResult` and `BoxFiltrationResult` now extend `FlatSimplices`.
- Repository scripts and examples moved to the new shapes:
  `scripts/check_box_oracle.mjs` and `scripts/check_geometry_oracles.mjs`
  (the CI oracle job; their Python verifiers read `materialize()`d lists),
  `test/cpp_coverage_driver.mjs`, `examples/node`, `examples/review`,
  `benchmarks/benchmark_wasm.mjs`, `benchmark_ellipsoid.mjs`,
  `benchmark_zigzag_memory.mjs` and `rust_core/bench_js.mjs`.

**Measured** (`benchmarks/flat_api/RESULTS.md`, every row and the
commands): the comparison harness of `bench/python-comparison` (678877aa)
with `benchmarks/flat_api/python_comparison.patch`, same inputs, bare calls,
Python and wasm rounds alternating, both answers compared outside the timer;
one run on the build before (07d79435) and one on this branch, Apple M2
Ultra, Node v24.4.0, GUDHI 3.12.0, other agents' work running. Median
milliseconds; in parentheses Python median / tda-wasm median of the same run
(> 1 = tda-wasm faster). S / L: Rips of 200 / 2,000 torus points (59,660 /
2,185,446 simplices, also the input of `computePersistence` and the Betti
functions), cubical 64^2 / 512^2 and 16^3 / 64^3, alpha 300 / 100,000 points,
k-fold 100 / 1,000 points, VOC 200 / 5,000 points.

| Method | Size | Python median (before / after run) | Before: object form | Before: `*Flat` twin | After |
|---|---|---:|---:|---:|---:|
| `computeRipsComplex` | S | 16.7 / 17.1 | 70.5 (0.24x) | 10.3 (1.62x) | 2.32 (7.40x) |
| `computeRipsComplex` | L | 1,218 / 961 | 3,677 (0.33x) | 732 (1.66x) | 88.4 (10.87x) |
| `computeRipsComplexFromDistanceMatrix` | S | 15.8 / 16.6 | 72.9 (0.22x) |  | 2.24 (7.44x) |
| `computeRipsComplexFromDistanceMatrix` | L | 1,234 / 993 | 3,483 (0.35x) |  | 99.0 (10.03x) |
| `computeRipsPipeline` | S | 31.8 / 32.6 | 29.6 (1.07x) |  | 7.51 (4.34x) |
| `computeRipsPipeline` | L | 2,684 / 1,987 | 2,010 (1.33x) |  | 312 (6.38x) |
| `computeRipsPipeline(..., { withSimplices: true })` | S | 40.5 / 43.3 | 33.6 (1.21x) |  | 7.79 (5.55x) |
| `computeRipsPipeline(..., { withSimplices: true })` | L | 3,094 / 2,583 | 2,316 (1.34x) |  | 349 (7.40x) |
| `buildRipsComplexHandle` | S | 2.17 / 2.17 | 2.25 (0.96x) |  | 1.81 (1.19x) |
| `buildRipsComplexHandle` | L | 80.4 / 74.4 | 83.8 (0.96x) |  | 56.9 (1.31x) |
| `computePersistence` | S | 50.7 / 45.5 | 105 (0.48x) | 42.2 (1.20x) | 10.3 (4.43x) |
| `computePersistence` | L | 3,173 / 3,114 | 5,054 (0.63x) | 2,822 (1.12x) | 454 (6.86x) |
| `computeBettiNumbers` | S | 20.8 / 18.9 | 77.4 (0.27x) |  | 8.83 (2.14x) |
| `computeBettiNumbers` | L | 1,249 / 1,195 | 3,433 (0.36x) |  | 391 (3.06x) |
| `computeBettiCurve` | S | 103 / 95.0 | 99.6 (1.04x) |  | 10.2 (9.29x) |
| `computeBettiCurve` | L | 5,889 / 5,318 | 6,227 (0.95x) |  | 456 (11.67x) |
| `computeCubicalComplex2D` | S | 1.74 / 1.73 | 16.0 (0.11x) |  | 0.39 (4.43x) |
| `computeCubicalComplex2D` | L | 70.8 / 67.2 | 1,150 (0.06x) |  | 22.4 (3.00x) |
| `computeCubicalComplex` (3D) | S | 2.14 / 2.19 | 35.0 (0.06x) |  | 0.58 (3.74x) |
| `computeCubicalComplex` (3D) | L | 103 / 108 | 2,417 (0.04x) |  | 36.8 (2.93x) |
| `computeWeightedAlphaComplex` | S | 6.35 / 6.66 | 34.7 (0.18x) | 5.85 (1.08x) | 2.93 (2.27x) |
| `computeWeightedAlphaComplex` | L | 5,523 / 5,416 | 4,278 (1.29x) | 1,489 (3.71x) | 1,437 (3.77x) |
| `computeKFoldCoverComplex` | S | 554 / 557 | 147 (3.77x) | 99.2 (5.58x) | 97.7 (5.70x) |
| `computeKFoldCoverComplex` | L | 8,054 / 7,875 | 2,018 (3.99x) | 1,458 (5.52x) | 1,394 (5.65x) |
| `computeVolumeOptimalCycle` (alpha + VOC) | S | 19.7 / 18.5 | 22.4 (0.88x) |  | 15.8 (1.18x) |
| `computeVolumeOptimalCycle` (alpha + VOC) | L | 1,017 / 968 | 790 (1.29x) |  | 600 (1.61x) |

- Faster than the Python counterpart on every changed method: Rips builders
  7.4x to 10.9x (the object form was 0.22x to 0.35x), Rips Pipeline 4.3x to
  7.4x, `computePersistence` 4.4x and 6.9x, Betti numbers 2.1x and 3.1x,
  Betti curve 9.3x and 11.7x, cubical cells 2.9x to 4.5x (against GUDHI's
  `all_cells()`, which does not sort), weighted alpha 2.3x and 3.8x; the Rips
  handle 1.2x and 1.3x against GUDHI's tree alone. The k-fold reference is
  the `rhomboidtiling` C++ CLI and the VOC reference HomCloud's PH trees,
  not GUDHI.
- Run-to-run noise: methods this branch did not change moved 1% to 25% in
  ratio between the two runs; the ratios compare two sides of one run.
- Objects on request: `materialize()` of the 2,185,446-simplex complex takes
  148 ms (min), of its 1,512,319 pairs 87 ms; `flatten()` back 56 ms.
- Module size: `persistent_cohomology.wasm` 1,588,901 -> 1,662,717 bytes
  (gzip -9 571,178 -> 597,300; brotli 424,860 -> 439,522): the Rust complex
  engines are added and GUDHI's simplex tree stays for the other builders.
  `dist/persistent_cohomology.js` 150,550 -> 136,031 bytes.

**Migration (downstream code).** Superseded by the
integration's table at the top of this section (the Čech, witness,
volume-optimal-cycle and representative rows below describe shapes the
integration replaced).

| Old | New |
|---|---|
| `g.computeXComplex(...).simplices` (Rips, alpha, k-fold, ellipsoid Rips, wing, box) | `materialize(g.computeXComplex(...))`, or read the typed arrays |
| `.vertices` (count), `.dimension`, `.dimensionCounts` of a complex | `flatComplexStats(complex)` |
| `g.computeXComplexFlat(...)`, `.flat` | `g.computeXComplex(...)` (the result is the flat arrays) |
| `g.computePersistence(complex.simplices, p).pairs` | `materialize(g.computePersistence(complex, p))` (pass the builder's result itself) |
| `g.computePersistence(hand-made Simplex[])` | `g.computePersistence(flatten(simplices))`, listing every face, faces not above cofaces |
| `g.computePersistence(g.computeCechComplex(...).simplices)` | `g.computeCechPipeline(..., { withSimplices: true })` |
| `g.computePersistenceFlat(c)` | `g.computePersistence(c)` |
| `persistence.pairsByDimension`, `.essentialCount`, `.dimension` | count the Float64Array: `pairs[3 i]` is the dimension, `pairs[3 i + 2] === Infinity` an essential class |
| `pipeline.persistence.pairs` / `.flatPairs`; `pipeline.complex.simplices` / `.flat` | `materialize(pipeline.pairs)` / `pipeline.pairs`; `materialize(pipeline.complex)` / `pipeline.complex` |
| `handle.persistence(p).pairs`; `handle.simplices().flat` | `materialize(handle.persistence(p))`; `handle.simplices()` |
| `g.computeRipsPersistence(...).pairs`, `g.computeCubicalPersistence*(...).pairs` | `materialize(...)` (or use the Float64Array) |
| `g.computeBettiNumbers(simplices, t).betti` | `Array.from(g.computeBettiNumbers(complex, t))` |
| `g.computeBettiCurve(simplices, grid)[i][d]` | `g.computeBettiCurve(complex, grid)[d][i]` |
| `g.computeCubicalComplex(dims, data).simplices[i].vertices[0]` / `.filtration`; `.dimensions`; `.totalCells` | `.cells[i]` / `.filtrations[i]`; `.shape`; `.cells.length` (`.dimensions[i]` is now the cell's dimension) |
| `g.computeVolumeOptimalCycle(g.computeWeightedAlphaComplex(pts).simplices, ...)` | `g.computeVolumeOptimalCycle(materialize(g.computeWeightedAlphaComplex(pts)), ...)` |

- Every builder result goes from `.simplices` to the typed arrays, and
  `computePersistence(complex.simplices)` becomes `computePersistence(complex)`
  then `materialize()` where `PersistencePair[]` is needed; a renderer can read
  the arrays directly. Čech persistence must use `computeCechPipeline` (the
  strict path refuses Čech's one-ulp inversions). A worker can post the three
  typed arrays back as transferables instead of a cloned `Simplex[]`. Mocks and
  argument-pinning tests need the new shapes.
- `computeRipsComplexPersistence` was removed by the engine routing:
  `materialize(g.computeRipsPersistence(points, dim, maxH, maxEdge))` gives the
  `{ dimension, birth, death }` pairs it returned.
- Code that builds a `PersistenceResult`-shaped object by hand keeps working:
  the type is still exported (the Ripser representative methods return it).

### Čech persistence on the Delaunay–Čech complex (2026-10-05)

- **New: `computeDelaunayCechComplex(points, dimension, maxRadius,
  maxSimplexDimension = 3)`**, with `computeDelaunayCechComplexFlat`,
  `computeDelaunayCechPipeline` and `buildDelaunayCechComplexHandle`, for
  points in dimension 1, 2 or 3 (`src/geom/delaunay_cech.hpp`): every face of
  the Delaunay triangulation, valued by the radius of the smallest ball
  enclosing its vertices. The triangulation is the alpha builder's (Geogram,
  here with equal weights, and its explicit lower-rank paths for collinear and
  coplanar input), with a Morton insertion order, Geogram's reorder off and
  its RNG reset (2D included) and repeated points merged onto their first copy
  before Geogram sees them, so the complex is a pure function of the input.
  Values are exactly monotone (a value below a facet's is raised to it; no
  such repair on any general-position cloud measured), so `maxRadius` leaves a
  closed complex; `Infinity` keeps the whole triangulation.
- **Changed: `computeCechPipeline` and `buildCechComplexHandle`** compute on
  the Delaunay–Čech complex for points in dimension 1 to 3 (on the full Čech
  complex above). By Bauer and Edelsbrunner (Trans. AMS 369, 2017) the two
  filtrations have the same diagram; here it is the diagram of
  `computeCechComplex` + `computePersistence` in every dimension below
  `maxSimplexDimension`, value bits included, on 213 seeded comparisons (1D to
  3D, several radii, fields 2, 3 and 5) and on the benchmark tori. In
  dimension `maxSimplexDimension` itself the truncated full complex has
  classes only the truncation creates (1,348,941 in H3 on 2,000 points at
  radius 0.15); they are no longer reported, nor is anything in dimensions at
  or above the dimension of the points. `{ withSimplices: true }` and
  `simplices()` return the Delaunay–Čech complex. **Migration:** to read the
  full Čech complex, call `computeCechComplex` or `computeCechComplexFlat`
  (unchanged); the diagram needs no change.
- **Changed: the full Čech builder's value rule** (`computeCechComplex*`, and
  the Čech Pipeline / Handle above dimension 3). A coface takes the enclosing
  ball of the first facet whose ball contains the vertex it omits (GUDHI's
  MEB filtration rule), not only its expansion parent's, and a ball computed
  from scratch takes its points in coordinate order, so one ball has one
  radius. The old rule rounded a shared ball twice: on `sphere_3d` (150
  points, radius <= 0.5, dimension 3) 2,008 facet/coface inversions and 1
  class one ulp long, on the 200-point torus at radius 0.35 1,515 inversions
  and 27 classes no longer than 8 ulps; now 0 and 0 on both, and none on 16
  general-position clouds. Same simplices; 18,234 of 58,953 values moved, by
  at most 6.6e-16 relatively; the CGAL-recorded fixtures pass unchanged.
  Inputs whose ties are not exact in double precision (a rotated or
  0.1-spaced grid, points on a circle) still have inversions, and classes a
  few ulps long in dimension >= the point dimension (WASM_HONESTY.md, row
  "Čech: filtration monotonicity").
- `computeCechComplex`, `computeCechComplexFlat`, `computeCechPipeline` and
  `buildCechComplexHandle` refuse a NaN `maxRadius` (it returned the vertices
  only).
- Measured (`benchmarks/delaunay_cech/RESULTS.md`): the inputs of
  benchmarks/python_comparison, byte for byte, radius <= 0.35 and <= 0.15,
  simplices up to dimension 3, Z/2; the library call alone, min / median
  milliseconds over 9 and 7 alternated rounds after warmup; Apple M2 Ultra,
  Node v24.4.0, Python 3.13.4, single-threaded; 1-minute load 11.2-14.9 on 24
  cores.

  | Call | 200 points | 2,000 points |
  |---|---:|---:|
  | GUDHI 3.12 `DelaunayCechComplex(precision='fast')` + `create_simplex_tree(r**2, output_squared_values=False)` + `compute_persistence(2, persistence_dim_max=True)` + intervals | 2.80 / 3.04 | 36.59 / 39.02 |
  | `computeCechPipeline`, after (Delaunay–Čech) | 2.76 / 2.85 | 27.79 / 28.78 |
  | `computeCechPipeline`, before (full Čech) | 98.98 / 103.73 | 4,747 / 4,918 |
  | `computeCechComplexFlat` (full Čech), after | 35.01 / 38.69 | 1,564 / 1,624 |
  | `computeCechComplexFlat` (full Čech), before | 84.74 / 88.41 | 3,618 / 3,681 |

  The pipeline is 36x (200 points) and 171x (2,000 points) faster than before
  by median, and 1.07x and 1.36x faster than GUDHI's by median (1.01x and
  1.32x by minimum). Its complex has 3,239
  and 41,718 simplices against 53,606 and 1,994,733; the diagrams have the
  same pairs per dimension as GUDHI's (H0 2,000, H1 2,623, H2 303 at 2,000
  points), within 2.5e-15.
- Degenerate input is handled by the triangulation's symbolic perturbation,
  with no fallback: bit for bit the full Čech diagram on integer, dyadic and
  BCC lattices, repeated points, all points equal, and collinear and coplanar
  sets; within 4 ulps (bit for bit in 20 of 28 runs) where the input's ties
  are not exact in double precision. On lattices the triangulation can keep
  flat cells along collinear hull points (10 flat triangles on a 6x6 integer
  grid) that GUDHI's does not; they leave the diagram unchanged.
- Tests: `test/delaunay_cech.test.mjs` (failure list E1-E9; writes a report),
  `test/native/test_delaunay_cech.cpp` (D1-D10, against a frozen copy of the
  previous Čech builder, `test/native/cech_reference.hpp`), GUDHI 3.12
  `DelaunayCechComplex` diagrams in precision `exact` and `fast` on 18 inputs
  (`test/fixtures/delaunay_cech/gudhi_oracle.json`, from
  `scripts/generate_delaunay_cech_oracle.py`): the same pairs per dimension
  everywhere, values within 8.4e-15 of the cloud's extent. The Čech cases of
  `test/engine_routing.test.mjs` now check the recorded simplex counts and H0
  diagrams, and the Pipeline / Handle diagrams against the full complex.
- `src/geom/alpha_complex.hpp` shares its affine-rank detection and its face
  tables with the new builder, and `gudhi_filtration_order` takes a
  dimension cap; `src/geom/regular_triangulation.hpp` gains optional
  repeated-site merging and a deterministic 2D order. Alpha and the k-fold
  cover do not use either option, and their native tests still pin them bit
  for bit.

### Witness complex and volume-optimal cycles: faster, typed arrays (2026-10-05)

Both were slower than their Python counterparts in the same-input comparison
(`bench/python-comparison`, 678877aa): the witness complex at 0.86x and 0.52x
of GUDHI's speed, the volume-optimal cycles at 0.77x / 0.78x of HomCloud's on
200 points. Profiled first, natively and in wasm (function-level profile of a
`--profiling-funcs` build): on 10,000 points / 300 landmarks, 64% of the
witness call sorted every landmark for every witness (`nearest_landmark_table`),
22% looked simplices up in a `std::map<std::vector<int>, double>`, 6% was
farthest-point sampling; on 300 points the map lookups were 55% and the embind
object list 28%. A volume-optimal-cycle call on 200 points spent 6.1 ms
building an embind `VectorSimplexData`, 6.4 ms in the merge tree (`std::map`
keyed by vertex vectors: ordering, face-closure check, incidence), and the
points-in benchmark row another 9.5 ms in `computeWeightedAlphaComplex`'s
object list.

- **`computeEuclideanWitnessComplex`** returns typed arrays as its primary
  result (`LazyComplexResult`: `.flat` = `{ vertices, offsets, filtrations }`
  in GUDHI's filtration order; `.simplices`, `vertices`, `dimension`,
  `dimensionCounts` as before, `.simplices` built on first read) and takes a
  plain array or a `Float64Array`. In `src/geom/witness_complex.hpp`, each
  witness's nearest landmarks come from `src/geom/kdtree.hpp` (2D and 3D, more
  than 64 landmarks) or a scan of all landmarks (otherwise), in (squared
  distance, landmark id) order and only as far as the enumeration reads them,
  eight at first and doubled on demand (GUDHI's `Active_witness` lists are lazy
  in the same way); simplices sit in a hash table per dimension keyed by the
  sorted vertex tuple; farthest-point sampling keeps the remaining points'
  coordinates in slot order and updates and scans in one pass.
- **`computeVolumeOptimalCycle` / `computeVolumeOptimalCyclesMergeTree`** take
  `Simplex[]`, `FlatSimplices` or a flat builder result (anything with
  `.flat`), packed into three typed arrays in JS and copied into wasm once each;
  the results come back as typed arrays and are shaped into the same
  `VolumeOptimalCycleResult` objects. `src/geom/volume_optimal_cycle.hpp`
  orders, deduplicates and checks the complex on flat arrays with a hash table
  per dimension, reuses the n-cells' facet lookups for their incidence, and
  builds the volume and boundary of the returned pairs only: the single-pair
  method no longer builds every pair's volume.
- **`src/geom/kdtree.hpp`**: leaves of up to 16 points with their coordinates
  copied in leaf order (Friedman, Bentley and Finkel 1977), and the k nearest
  kept in a sorted buffer instead of a heap; same API, same results and order
  (`test_kdtree.cpp` unchanged), 1.7x faster k-nearest queries in wasm on the
  witness's landmark queries (300 landmarks, k = 8). Its first user is the
  witness builder.
- **Same results.** Recorded from the unmodified engine first
  (`test/fixtures/witness_voc/oracle.json`, from a build of 07d79435) and
  compared in `test/witness_voc.test.mjs`: 42 witness complexes (grids,
  duplicated and identical points, dimensions 1 to 8, relaxation 0 to +Infinity
  and NaN, up to 10,000 points / 300 landmarks) as the same set of simplices
  with the same value bits, and in fact the same list, order and statistics;
  15 volume-optimal-cycle inputs (up to the 142,347-simplex alpha complex of
  5,000 points, shuffled, duplicated, tied, two congruent cavities) with every
  result, value bit, volume simplex and boundary simplex in the same order,
  through all three input forms; the same refusal messages. Natively,
  `test_witness_fast.cpp` and `test_volume_optimal_fast.cpp` compare the new
  C++ with frozen copies of the old (`witness_reference.hpp`,
  `volume_optimal_reference.hpp`) on 190 witness configurations, farthest-point
  sampling landmark for landmark, and alpha complexes, shuffles and refusals
  for the merge tree. In the timing runs below the harness's own checks pass on
  every row: GUDHI's complexes (the same simplices, values within 1.4e-13
  relatively) and HomCloud's pairs, volumes and boundaries (all 7,407 at 5,000
  points).
- **Timings**, `benchmarks/python_comparison` protocol (same input files,
  interleaved rounds, gc outside the timer; median ms, Python time / ours in
  brackets), before (07d79435) and after this change, measured back to back on
  the Apple M2 Ultra with other work running (load 10-18):

  | Function | Input | Before | After | Python |
  |---|---|---:|---:|---:|
  | `computeEuclideanWitnessComplex` | 300 points, 30 landmarks | 2.67 (0.78x) | 0.65 (3.22x) | GUDHI 2.08 |
  | same | 10,000 points, 300 landmarks | 172.2 (0.53x) | 20.4 (4.54x) | GUDHI 92.3 |
  | `computeVolumeOptimalCyclesMergeTree`, points in through `computeWeightedAlphaComplex` | 200 points | 26.1 (0.75x) | 10.4 (1.87x) | HomCloud PH trees 19.4 |
  | same, through `computeWeightedAlphaComplexFlat` | 200 points | - | 2.80 (6.93x) | same |
  | `computeVolumeOptimalCycle`, through `computeWeightedAlphaComplex` | 200 points | 25.2 (0.70x) | 13.2 (1.31x) | HomCloud PH trees 17.4 |
  | same, through `computeWeightedAlphaComplexFlat` | 200 points | - | 2.57 (6.76x) | same |
  | `computeVolumeOptimalCyclesMergeTree`, through `computeWeightedAlphaComplex` | 5,000 points | 863 (1.34x) | 257 (4.41x) | HomCloud PH trees 1,131 |
  | same, through `computeWeightedAlphaComplexFlat` | 5,000 points | - | 84.1 (13.4x) | same |
  | `computeVolumeOptimalCycle`, through `computeWeightedAlphaComplex` | 5,000 points | 787 (1.11x) | 241 (3.83x) | HomCloud PH trees 924 |
  | same, through `computeWeightedAlphaComplexFlat` | 5,000 points | - | 71.5 (12.9x) | same |

  Against HomCloud's LP (`optimal_volume()`), the single-pair rows go from
  1.69x / 1.52x to 3.18x / 4.81x through `computeWeightedAlphaComplex` and
  16.4x / 16.2x through the flat builder. The volume-optimal-cycle call alone
  (complex built outside the timer): 200 points 15.7 -> 0.91 ms (`Simplex[]`
  in) / 0.81 ms (typed arrays in) for all pairs, 15.0 -> 0.70 / 0.63 ms for
  one; 5,000 points 648 -> 30.0 / 27.4 ms and 540 -> 21.9 / 18.0 ms. Through
  `computeWeightedAlphaComplex` most of the remaining time is that method's
  object list (9-10 ms at 200 points, 205 ms at 5,000), which this change does
  not touch.
- Module size: `persistent_cohomology.wasm` 1,588,901 -> 1,609,647 bytes
  (gzip -9 571,178 -> 577,189; brotli 424,860 -> 428,680).
- **Behaviour changes**: a `Simplex[]` vertex id that is not an integer in the
  `int` range is refused with a message by the volume-optimal-cycle methods
  (embind truncated 1.5 to 1 and wrapped 2^31); a vertex set listed twice with
  values +0 and -0 keeps the one listed first (the old code kept whichever
  `std::sort` placed first). The C++ witness builder refuses non-finite
  coordinates (the wrapper always did).
- **Migration** (superseded by the integration's table at the top of this
  section: the witness now returns the typed arrays themselves and the
  volume-optimal-cycle methods take and return typed arrays):
  - `computeEuclideanWitnessComplex(...)` returns `LazyComplexResult`. Code
    that reads `.simplices`, `.vertices`, `.dimension` or `.dimensionCounts`
    keeps working; JSON, spread and structured clone see the same enumerable
    shape. Read `.flat` for the typed arrays, and pass a `Float64Array` to skip
    the plain-array copy.
  - `computeVolumeOptimalCycle(s)(MergeTree)`: no change needed for `Simplex[]`
    input. Pass `computeWeightedAlphaComplexFlat(points)` (or any `.flat`) as it
    is instead of its `.simplices`. Vertex ids must be integers that fit an
    `int`.
  - Raw module exports: `computeEuclideanWitnessComplex`,
    `computeVolumeOptimalCycle`, `computeVolumeOptimalCyclesMergeTree` and the
    embind classes `VolumeOptimalCycleResult`, `VectorVolumeOptimalCycleResult`
    are removed; `euclideanWitnessComplexFlat`, `volumeOptimalCycleFlat` and
    `volumeOptimalCyclesFlat` replace them.
  - C++ (`src/geom/`): `euclidean_weak_witness_complex_by_dimension` returns a
    `WitnessComplex` (per-dimension flat arrays; `euclidean_weak_witness_complex`
    still returns `WitnessSimplex`es); `weak_witness_complex_from_table`
    requires non-negative landmark ids; `volume_optimal_cycles_merge_tree_flat`
    and `volume_optimal_cycle_merge_tree_flat` take a `FlatComplexView` and
    return a `VolumeOptimalCycleBatch`, with the nested-vector functions kept
    as wrappers; `KDTree::build` copies the coordinates, so the caller's array
    need not outlive the tree.

### Rips H1: the edge collapse only where it pays (2026-10-05)

At `maxDim` 1, `computeRipsPersistence*` reduce the uncollapsed filtration
and fall back to the edge-collapsed one when one working column outgrows a
budget. That budget was `max(2^20, 2m)` heap entries (m edges) on every
input. On the benchmark torus (1,000 points, no threshold) it ran out 12 ms
into a reduction that would have finished in about 100 ms (native), and the
collapse and collapsed reduction that replaced it took 205 ms by themselves:
the collapse keeps 11% of that torus's 404,484 edges (52% of a 10D cloud's)
at a high cost per edge, so the fallback threw away a run that needed no
help and paid more for the second one. The collapse pays where the data is
low-dimensional at large scale: on a noisy circle it keeps 11,550 of 298,585
edges, and the uncollapsed reduction runs to seconds.

The budget now depends on that shape, read in O(1) off the sorted edge
lengths (`rust/tda-core/src/rips/mod.rs`, `auto_limit`). If the number of
pairs within distance r grows at least like r^2.2 between the 5% and 25%
quantiles (`q25 / q05 <= 2.078`, a large-scale correlation-dimension
estimate of 2.2 or more), the uncollapsed run may grow its working column to
128 MiB (2^24 heap entries over Z/2, 2^23 over Z/p) before the collapse takes
over; otherwise the old budget stays. Measured estimates: noisy circles and
thin annuli 1.0-1.6, squares and spheres 1.8-2.1, tori with a thin tube (at
most a quarter of the ring radius) 1.9-2.2, where the collapse wins; fatter
tori and Klein bottles 2.2-2.4, cubes 2.6, 10D clouds 6.6.

The diagrams do not change, every bit: the policy only picks which of two
exact computations runs. `cargo test` checks both against brute force; the
before/after runs below compared the sorted diagrams of the two builds bit
for bit on 41 point clouds (native and wasm) and on the benchmark torus's
distance matrices; the routing oracle passes.

Complete Rips (no threshold), H0-H1 unless noted, before -> after; medians
of alternated runs on a shared machine (21 rounds for these rows):

| Input | wasm (`computeRipsPersistence`) | native (`tda-core`) |
|---|---|---|
| 2D uniform, 200 points | 0.8 -> 0.8 ms | 0.6 -> 0.6 ms |
| 2D uniform, 1,000 points, threshold 0.15 | 3.2 -> 3.3 | 2.4 -> 2.4 |
| sphere, 500 points, threshold 0.5, H0-H2 | 1.6 -> 1.5 | 1.2 -> 1.2 |
| noisy circle, 800 points | 169 -> 169 | 115 -> 114 |
| torus (R 1, r 0.4), 200 points | 1.9 -> 1.9 | 1.3 -> 1.2 |
| torus, 1,000 points | 314 -> 138 | 236 -> 101 |
| the same as a 1,000 x 1,000 matrix (`...FromDistanceMatrix`, 7 rounds) | 320 -> 144 | |
| 10D uniform cloud, 300 points | 3.8 -> 3.7 | 2.8 -> 2.8 |
| 10D uniform cloud, 1,000 points | 840 -> 100 | 653 -> 78 |
| 10D uniform cloud, 150 points, H0-H2 | 8.2 -> 8.3 | 6.1 -> 6.1 |

A wider sweep (3 to 7 rounds, wasm) finds where the choice loses: on fat tori
whose uncollapsed reduction is about as slow as the collapse, or outgrows
128 MiB and is then abandoned later than before. Torus with r = 0.3 and
1,000 points +17%; r = 0.4 with 600 points +19%; r = 0.4 and 0.3 with 1,500
points +20% and +37%; a Klein bottle of 1,000 points in R^4 +22%; the
2,000-point benchmark torus without threshold +4%. It wins on tori with
r = 0.35 to 0.6 (-23% to -83%), a noisier torus (-38%), a noisy circle in
R^10 (-20%) and the 10D cloud of 2,000 points (4,546 -> 314 ms). Thin tori,
cylinders, annuli, figure-eights, spheres, squares, cubes and 4D or 6D clouds
take the same path as before. Memory: process RSS after one call (wasm)
grows from 96 to 184 MiB on the 1,000-point torus and reaches about 400 MiB
at most in the sweep (the Klein bottle, the 1,500-point torus), where the
old policy stayed under 170 MiB; the radix heap's buckets hold two to three
times the entries the budget counts. A 64 MiB budget would halve that and
still fix the benchmark torus (5.5 M entries at most), but costs +58% on the
r = 0.3 torus and +29% on the Klein bottle (native).

### Rips representatives in the Rust core; the vendored Ripser removed (2026-10-05)

Representatives of Rips bars are computed by the Rust core
(`rust/tda-core/src/rips/reps.rs`), and the vendored Ripser that served them
(`third_party/ripser/`, its build flags and the four Ripser files the package
shipped) is gone. Backward compatibility was not kept: the methods are
renamed and take an options object. (The result shape in the table below,
`RipsRepresentativesResult` with lazy `representatives` and non-enumerable
typed arrays, was replaced by the integration: the methods return
`RipsRepresentatives`, typed arrays, and `materialize()` gives the objects;
see the integration's table at the top of this section.)

| Before | After |
|---|---|
| `computeRipsPersistenceRipserWithRepresentatives(points: number[], dimension, maxDim, threshold?, modulus?, representativeDims?)` | `computeRipsPersistenceWithRepresentatives(points: number[] \| Float64Array, dimension, maxDim, threshold?, modulus?, { kind?, dimensions? })` |
| `computeRipsPersistenceRipserWithRepresentativesFromDistanceMatrix(distanceMatrix: number[], numPoints >= 2, ...)` | `computeRipsPersistenceWithRepresentativesFromDistanceMatrix(distanceMatrix: number[] \| Float64Array, numPoints >= 1, ..., { kind?, dimensions? })` |
| 6th argument `representativeDims` | `options.dimensions` (same default `0..maxDim`, same "above maxDim ignored") |
| cycles only | `options.kind`: `'cycles'` (default, finite pairs) or `'cocycles'` (every pair, essential ones included) |
| `modulus` a prime in [2, 251] | a prime in [2, 46337], as `computeRipsPersistence` |
| `RipserRepresentativeCycle { dimension, birth, death, simplices, coefficients, vertices }` | `RipsRepresentative { pairIndex, dimension, birth, death, simplices, coefficients, vertices }`; `pairs[pairIndex]` is its bar |
| `RipserRepresentativesResult { pairs, dimension, pairsByDimension, essentialCount, representatives }` | `RipsRepresentativesResult`: the same fields plus `kind`; `representatives` materialized on first read; non-enumerable `flatPairs` and `flatRepresentatives` (`pairIndex`, `simplexOffsets`, `vertexOffsets`, `vertices`, `coefficients` typed arrays) |
| representatives in Ripser's emission order; simplices in its order | representatives in pair order; simplices in filtration order |
| H0 cycle: the roots of the two components the death edge joins | H0 cycle: the two ends of the death edge (its boundary) |
| one point refused | accepted (one essential class; it has a cocycle) |
| errors "Ripser representative cycles failed: ..." / "... from distance matrix failed: ..." | "Rips persistence with representatives failed: ..." / "Rips persistence with representatives from distance matrix failed: ..." |
| validation "representativeDims must be an array of integers" / "representativeDims entries must be non-negative integers" | "dimensions must be an array of integers" / "dimensions entries must be non-negative integers"; also "kind must be 'cycles' or 'cocycles'", "options must be an object" |
| module exports `computeRipsPersistenceRipserWithRepresentatives(FromDistanceMatrix)` (embind objects) | `ripsRepresentativesFlat`, `ripsRepresentativesFromDistanceMatrixFlat` (typed arrays) |
| `docs/RIPSER.md`, `test/ripser*.test.mjs`, `benchmarks/benchmark_ripser_representatives.mjs` | `docs/RIPS_REPRESENTATIVES.md`, `test/rips_representatives*.test.mjs` + `test/rips_square.test.mjs`, `benchmarks/benchmark_rips_representatives.mjs` |

- **Cocycles** are the cohomology reduction's own columns (what ripser.py's
  `do_cocycles` returns). **Cycles** come from a homology reduction over the
  boundary columns of the cohomology pass's death simplices, exhaustive past
  the pivot like Ripser's `tight-representative-cycles` branch. Both run on
  the uncollapsed filtration; `computeRipsPersistence`'s edge collapse would
  change the complex they live in.
- **Checked, oracle first.** `test/fixtures/rips_representatives/oracle.json`
  was recorded from the Ripser build (07d79435) before any change: the
  diagrams of 80 inputs, and the check of all 2,816 cycles that build
  returned (every one passed). `test/rips_representatives.test.mjs` then
  requires, on those inputs plus three in fields 257 and 46337: the recorded
  diagrams every bit (79 inputs; the 80th, one point, the old method
  refused) and `computeRipsPersistence`'s; and of every representative,
  against the input (`check.mjs`): a cycle has zero boundary over Z/p, lives
  at the birth, and is in Z(K_<b) + B(K_d) but not in Z(K_<b) + B(K_<d)
  (linear algebra over Z/p, 590 bars); a cocycle has zero coboundary below
  the death, a non-zero one at the death value, and lives in [birth, death];
  per bar value the pairings <cocycle, cycle> form an invertible matrix.
  ripser.py 0.6.15's cocycles (`ripser_py.json`) pass the same checker,
  pair invertibly with our cycles, and 205 are cohomologous to ours at the
  birth. `rust/tda-core/tests/rips_representatives.rs` repeats the checks
  against the explicit complex of 1,240 random small inputs.
- **Bounded memory.** Without the collapse a long-lived class in a dense
  filtration can fill a working column with tens of millions of entries.
  Working columns are compacted as they grow and bounded at 256 MiB; past it
  cocycles are refused (`input too large`; the Rust allocator would have
  aborted the module), and cycles are recomputed on the collapsed filtration
  (its cycles are cycles of the Rips complex, of the same bars). A 2,000-point
  noisy circle at the enclosing radius: cycles in 1.4 s, cocycles refused in
  0.5 s; the Ripser path threw `std::bad_alloc` after 6.3 s.
- **Faster than ripser.py with cocycles.** Same inputs and protocol as
  `benchmarks/python_comparison` on `bench/python-comparison` (complete Rips,
  H0-H1, H1 representatives; ratio = ripser.py `do_cocycles=True` / ours,
  medians): 200-point torus 5.77 (cycles) / 6.25 (cocycles), its 200 x 200
  matrix 5.46 / 5.95, 1,000 points 5.97 / 5.96, 1,000 x 1,000 matrix
  5.64 / 5.69. The Ripser path was 0.78, 0.67, 0.70 and 0.73 in the same rows.
  Against that path on the fixtures (`benchmarks/benchmark_rips_representatives.mjs`,
  every dimension): 4.0x (60-point circle) to 22x (240-point rings, H0-H2);
  the 150-point sphere at the enclosing radius, H0-H2, 269 -> 65 ms.
- Module size: `persistent_cohomology.wasm` 1,588,901 -> 1,566,706 bytes
  (gzip -9 571,178 -> 565,633; brotli 424,860 -> 421,038).

### Engine routing: timings, memory and module size (2026-10-05)

Measured with `benchmarks/engine_routing/` (protocol, medians and every case
in its `RESULTS.md`): each routed method on the build before the routing
(`a1794308`) and on the routed build, same inputs, one Node process, rounds
alternating between the builds, after checking that both return the same
answer. Minimum milliseconds; Apple M2 Ultra, Node v24.4.0, other work
running.

| Method (before -> after) | Input | Before | After |
|---|---|---:|---:|
| `computeRipsComplexPersistence` -> `computeRipsPersistence` | 200 points in 2D, complete, H0-H1 | 5,196 | 0.94 |
| same | 1,000 points, threshold 0.1 | 333.3 | 2.01 |
| same | 400-point sphere, threshold 0.5, H0-H2 | 372.4 | 1.07 |
| `computeRipsComplexPersistence` -> `computeRipsPipeline(..., { withSimplices: true })` | 200 points, complete 2-skeleton | 4,813 | 659.3 |
| `computeRipsPersistenceRipser` -> `computeRipsPersistence` | 200 / 1,000 points / 400-point sphere | 6.58 / 14.0 / 19.3 | 0.79 / 2.00 / 1.02 |
| `computeRipsPersistenceRipserFromDistanceMatrix` -> `computeRipsPersistenceFromDistanceMatrix` | 300 x 300 | 22.7 | 2.57 |
| `computeRipsComplexManual` / `...FromDistanceMatrixManual` -> `computeRipsComplex` / `...FromDistanceMatrix` | 100 points, k = 2 | 188.9 / 184.3 | 186.5 / 185.9 |
| `computeRipsPersistenceRipserWithRepresentatives` (float -> double) | 200 points | 8.72 | 8.74 |
| `computeCubicalPersistence2D` (T) | 256^2 / 1024^2 | 78.9 / 2,179 | 4.15 / 75.5 |
| `computeCubicalPersistenceFromVertices2D` (V) | 256^2 / 1024^2 | 17.4 / 362.1 | 4.17 / 69.8 |
| `computeCubicalPersistence`, 3D | 64^3 over Z/2 / Z/3 | 1,242 / 1,405 | 197.5 / 238.0 |
| `computeCubicalPersistenceFlat` -> `computeCubicalPersistence` | 1024^2 | 2,287 | 83.3 |
| `computeCubicalPersistenceFromVertices2DFlat` -> `computeCubicalPersistenceFromVertices2D` | 1024^2 | 313.0 | 70.4 |
| `computeBottleneckDistance` | 200 / 1,000 / 2,000 points a side | 12.8 / 486.3 / 1,989 | 0.35 / 9.67 / 29.5 |
| `computeWassersteinDistance`, q = 1 (Hera 1% -> exact) | 200 / 1,000 / 2,000 | 8.86 / 95.2 / 326.4 | 0.84 / 25.3 / 117.2 |
| `computeWassersteinDistance`, q = 2 (Hera 1% -> exact) | 200 / 1,000 / 2,000 | 26.5 / 315.2 / 1,119 | 0.87 / 27.0 / 122.6 |
| `computeWassersteinDistanceGreedy`, q = Infinity | 1,000 | 474.8 | 10.1 |
| `computeAlphaComplexPersistence` -> `computeWeightedAlphaPipeline(..., { withSimplices: true })` | 10,000 points in 3D | 1,015 | 131.3 |
| `computePersistence`, Z/2 / Z/46337 | Rips 2-skeleton of 100 points, 166,750 simplices | 290.0 / 1,012 | 258.4 / 259.9 |
| `computePersistenceFlat` | same | 115.9 | 81.9 |
| `computeBettiCurve` (8 values) / `computeBettiNumbers` | same | 264.3 / 158.3 | 238.8 / 163.3 |
| `buildRipsComplexHandle(...).persistence()` (persistence only) | 200 points, complete 2-skeleton | 900.7 | 441.7 |
| `computeRipsPipeline` | same | 1,044 | 688.9 |
| `computeCechPipeline` | 150-point sphere, r <= 0.5, k = 3 | 234.1 | 216.5 |
| `computeEllipsoidRipsPipeline` / `computeEllipsoidCechPipeline` | circle, 300 / 120 points | 57.8 / 16.7 | 42.9 / 16.1 |
| `computeWingPipeline` / `computeBoxFiltrationPipeline` / `computeKFoldCoverPipeline` | circle 200 / circle 100 / 40 points | 85.2 / 116.9 / 10.6 | 67.1 / 99.3 / 10.3 |

- Slower after the routing: `computeBettiNumbers`, by 3% in this run and
  -2% to +11% over six pairs of single-instance processes; it reduces only
  the subcomplex at the value (3 ms in either build), and the simplex
  validation added in this release is a pass over the whole list (2 ms for
  166,750 simplices). The `*Manual` replacements, the representative-cycle
  method and the k-fold pipeline are within 1% either way.
- Peak wasm memory (fresh process per call; both builds start at 16.2-16.3
  MiB): lower or unchanged everywhere except the exact Wasserstein distance,
  which holds the dense transport problem: 35 MiB at 1,000 points a side and
  138 MiB at 2,000, where Hera stayed in the initial 16 MiB. Lower, for
  example: Rips through GUDHI at 200 points 470 -> 16 MiB, the Rips pipeline
  and handle at 200 points 434 -> 212 MiB, cubical 1024^2 T 208 -> 49 MiB,
  3D 64^3 89 -> 45 MiB (Z/2) and 76 MiB (Z/3), bottleneck at 2,000 points
  111 -> 16 MiB, `computePersistence` 70 -> 41 MiB.
- Module size: `persistent_cohomology.wasm` 1,366,224 -> 1,588,901 bytes
  (gzip -9 481,888 -> 571,178; brotli 352,019 -> 424,860). The separate Rust
  module it absorbs (`dist/rs`, 215,312 bytes of wasm and 9,234 of JS) is
  gone, so the wasm a page loads grows by 7,365 bytes (gzip 8,504, brotli
  8,268) when it used both.
- The build links the Rust core without its copies of libc and libm: Rust's
  `compiler_builtins` carries weak `memcpy`, `memmove`, `memset`, `memcmp`,
  `bcmp`, `strlen` and libm functions (`floor`, `fmod`, `sqrt`, `fma`,
  `cbrt`, ...), which wasm-ld found before emscripten's system libraries, so
  the C++ of the module called them too since the Rust core was linked
  (measured in wasm: 1 MiB copies 27% slower than emscripten's `memcpy`,
  small copies alike). No value changed: a link trace shows that the libm
  functions the module calls are `floor`, `sqrt`, `fabs` (inside libc's own
  `pow`, `hypot` and argument reduction) and `fmax` (Rust core), exact in
  either implementation. `scripts/build_ph.sh` now deletes those 79 members
  from the archive it links; C++ and Rust both use emscripten's libc and
  libm.

### Persistence of explicit complexes through the twist reducer (2026-10-05)

- `computePersistence`, `computePersistenceFlat`, `computeBettiNumbers`,
  `computeBettiCurve` and the Pipeline / Handle persistence of every
  simplex-tree builder (Rips complex, Čech, ellipsoid Rips and Čech, wing,
  box, k-fold) no longer run GUDHI's `Persistent_cohomology`. They reduce the
  same simplex tree with `src/geom/twist_persistence.hpp` (until now used by
  alpha only), read through `src/geom/simplex_tree_view.hpp` in GUDHI's
  filtration order with GUDHI's keys and boundary order. The tree is built as
  before (`insert_simplex_and_subfaces`: implied faces, the smallest value
  among the listed cofaces, duplicates and vertex order folded in; the
  builders' trees with faces above a coface lowered first), so the semantics
  are GUDHI's.
- Two reductions with the same output: the homology one (clearing by
  decreasing dimension, Chen-Kerber) and a cohomology one (coboundary
  matrices by increasing dimension, youngest column first, clearing from
  below, as in Ripser). `persistence_diagram_auto` takes cohomology when the
  top dimension has more simplices than the one below (a Rips or other flag
  skeleton) and homology otherwise (alpha keeps homology). Measured natively
  on a complete Rips 2-skeleton of 200 points (1,333,500 simplices): reading
  the tree 451 ms, then homology 2,777 ms, cohomology 45 ms, GUDHI's
  cohomology 930 ms (Z/2); on a 10,000-point alpha complex homology 21 ms,
  cohomology 32 ms. Both agree with GUDHI pair for pair and in order on every
  native trial.
- Same pairs, same values, same order. Checked against the oracle recorded
  before the change: 26 simplex lists (non-closed, non-monotone, duplicates,
  unsorted, repeated vertices, large and negative ids, empty simplices,
  +/-Infinity, signed zeros, torsion, a 6-simplex closure, random complexes
  of up to 3,000 top simplices) over fields 2, 3, 5, 11 and 46337, the
  complexes of 13 builders over the same fields through the two-call path,
  Pipeline and Handle, and Betti numbers and curves. Natively,
  `test/native/test_tree_persistence.cpp` compares the reducer with GUDHI on
  the same trees: 2,010 random lists, fields 2 to 11 and 46337, bit for bit
  and in order.
- Refused now, with a message: a vertex id of -1 (GUDHI's null vertex; it was
  an exception with no message), a NaN value (GUDHI sorted it with a
  comparator that is then no order: the recording shows garbage pairs, and a
  trap on a reused instance), a non-integer vertex id (embind truncated 1.5 to
  1). Vertex ids are integers that fit an `int`; values may be +/-Infinity.
- GUDHI's cohomology remains for cubical grids other than 2D and 3D and for
  the raw exports `getPersistentPairs` and `computePersistentBettiNumbers`.

### Engine routing: one module, the Rust core behind the class methods, exact diagram distances (2026-10-05)

- **One wasm module.** The Rust persistence core (`rust/tda-core`) is linked
  into `dist/persistent_cohomology.wasm` through a thin C-ABI static library,
  `rust/tda-core-c` (built for `wasm32-unknown-emscripten` by
  `scripts/build_ph.sh`, `panic = "abort"`, `+simd128`; the only unsafe Rust).
  It shares the module's one linear memory and malloc, so Rips, cubical and
  distance computations need no second wasm memory. The separate wasm-bindgen
  module and its TypeScript API (`dist/rs/`, `src/rust_core.ts`,
  `tda-wasm/rust_core`, `initRustCore`, `rustRipsPersistence*`,
  `rustCubicalPersistence2D/3D`, `flatPairsToPersistenceResult`,
  `npm run build:rust`) are removed: the class methods cover them. Building the
  wasm now needs cargo and the `wasm32-unknown-emscripten` Rust target.
- **Routed methods** (the diagrams were recorded from the unmodified engine
  first, `test/fixtures/engine_routing/oracle.json`, and every routed result is
  compared with that recording in `test/engine_routing.test.mjs`):
  - `computeRipsPersistence(points, dimension, maxDim, threshold?, modulus?)`
    and `computeRipsPersistenceFromDistanceMatrix(...)`, new, Rust core. Same
    multiset of pairs, every value bit, as GUDHI's `Rips_complex` +
    persistence on dimensions 0..maxDim (18 point clouds, 6 distance matrices,
    finite, infinite and tiny thresholds, fields 2 to 46337). They replace
    `computeRipsComplexPersistence` and `computeRipsPersistenceRipser*`.
  - `computeCubicalPersistence` on 2D and 3D grids, `computeCubicalPersistence2D`
    and `computeCubicalPersistenceFromVertices2D`: Rust core, GUDHI's (T) and the
    former C++ union-find's (V) multiset of pairs on 27 grids (11 images T,
    8 volumes, 8 images V), fields 2 to 46337;
    1D and 4D grids stay on GUDHI with the same pairs in the same order.
  - `computeBottleneckDistance(ForDimension)`: an exact solver ported from
    ot-wasm, with the same value bits as the C++ solver it replaces on every
    oracle case, and within 1e-9 of the CGAL-backed GUDHI values that pinned
    that solver (moved from the native suite to
    `test/fixtures/diagram_distances/cgal_bottleneck.json`).
  - `computeWassersteinDistance(ForDimension)`: exact, ported from ot-wasm
    (network simplex on the diagonal-augmented transport problem; its pivot
    is derived from LEMON 1.3.1's `NetworkSimplex`, BSL-1.0, notice in
    THIRD_PARTY_LICENSES.md since 2026-10-10), instead of Hera's auction.
    Checked against GUDHI 3.12 + POT's exact solver (ot-wasm's
    fixture, `test/fixtures/diagram_distances/persistence.json`, 1e-12
    relative), SciPy's assignment solver (1e-12) and a brute force.
  - `computeWeightedAlphaPipeline(points, undefined, p, { withSimplices: true })`
    returns the complex and the pairs (order included) that the removed
    `computeAlphaComplexPersistence` returned, on 16 alpha cases, fields 2 and 3.
- **Behaviour changes** (measured on the oracle):
  - Wasserstein values: Hera at its default 1% bound was above the exact value
    by up to 2.1e-4 relatively at q = 1, 4.2e-5 at q = 2, 3.7e-4 at q = 3 (it
    returned the exact value in 39 of 52, 43 of 52 and 37 of 46 comparisons);
    at Hera's 1e-6 bound the two agree to 4.3e-16. The exact solver refuses
    diagrams whose dense transport problem exceeds 2^24 arcs (about 4,095
    points a side, 533 MiB), which Hera approximated.
  - Rips persistence values are doubles: the float32 values of the removed
    Ripser methods differ from them by at most 4.4e-8 (5.8e-8 relatively) over
    7,700 pairs. The vendored Ripser that remains (representative cycles) was
    switched to double too, so its pairs equal `computeRipsPersistence`'s; the
    README octagon's representative lists the same edges in another order.
  - `computeRipsPersistence` reports H_0..H_maxDim only; the removed
    `computeRipsComplexPersistence(..., k)` also reported the never-dying
    H_k classes of the truncated k-skeleton (`computeRipsPipeline` still does).
  - Pair order within a dimension, for the routed Rips and cubical methods, is
    the Rust core's instead of GUDHI's.
  - Rips: one point and a 1 x 1 matrix are accepted (one essential class); a
    threshold of 0 is accepted; negative distances are refused (they were
    accepted); coefficient fields go up to 46337 (were 251 on the Ripser path;
    the Rust field was widened, with brute-force checks at 257, 1009 and
    46337); `maxDim` above 9 is refused.
  - Distances: pairs that are not persistence pairs (NaN, death below birth, a
    birth of +Infinity, a death of -Infinity) are refused on every distance
    method, greedy included, naming the pair. The old engine returned numbers
    for them (bottleneck 0.5 for a NaN birth) or aborted inside Hera.
  - Error messages of the routed methods: the Rips methods keep the removed
    Ripser methods' texts (the field message now says [2, 46337]); the
    distance and cubical methods keep theirs; Rust-side errors arrive as
    "Rips persistence failed: invalid input: ..." and similar.
- **Two defects of ot-wasm's solver (d7a97ba) fixed in the port**, found by
  this oracle; they remain in ot-wasm. Its pricing tolerance was 1e-12 of the
  largest cost of any arc, so a far pair that is never priced could make it
  huge: two diagrams with one pair 10^6 apart gave W_3 = 1.562 for a true
  1.005 (q = 1 and 2 happened to pass). It also ignored improvements below
  that tolerance, so W_3(X, X) was 1.4e-4 on a 300-point diagram. Here the
  tolerance is scaled by the largest priced cost, and a final pass from
  recomputed potentials enters every arc whose reduced cost is negative beyond
  its own rounding; W_q(X, X) = 0 for q up to 7 and the brute force agrees on
  diagrams with far outliers (`rust/tda-core/tests/diagram_distances.rs`).
  Measured natively it costs 10% (q = 1, 2) to 30% (q = 3).
- **Removed**, with their replacements: `computeRipsComplexManual`,
  `computeRipsComplexFromDistanceMatrixManual` (same complex as
  `computeRipsComplex*` on symmetric input, recorded); `computeRipsComplexPersistence`;
  `computeRipsPersistenceRipser*`; `computeAlphaComplexPersistence`;
  `computeCubicalPersistenceFlat` and `computeCubicalPersistenceFromVertices2DFlat`
  (their object twins now return `flatPairs`); the `epsilon` parameter of the
  bottleneck methods (it was ignored); the `options` / `relativeError`
  parameter of the Wasserstein methods and the `WassersteinOptions` type; the
  `coeffField` parameter of `computeCubicalPersistence2D` (a 2D diagram does not
  depend on it). Raw module exports removed with them: the Manual Rips
  builders, `computeRipsPersistenceRipser*`, `computeCubicalPersistence*`
  (object-returning), `computeBottleneckDistance*`, `computeWassersteinDistance*`
  except the greedy ones; added `ripsPersistenceFlat`,
  `ripsPersistenceFromDistanceMatrixFlat`, `bottleneckDistanceFlat`,
  `wassersteinDistanceFlat`. Hera (`third_party/hera`), `src/geom/bottleneck.hpp`
  and `src/geom/vertex_cubical_persistence.hpp` are deleted, with their native
  tests (12 of 270).

### Weighted alpha: bulk builder and a direct reducer (2026-10-05)

- `src/geom/alpha_complex.hpp` keeps each dimension of the weighted alpha
  filtration as one sorted array of vertex tuples with a facet table, found by
  sorting each dimension's facets once, instead of enumerating every face of
  every cell and binary-searching each facet. The triangulation, the sweep
  order and the sweep's floating-point operations are unchanged.
- The four alpha entry points (`computeWeightedAlphaComplex`,
  `computeWeightedAlphaComplexFlat`, `computeWeightedAlphaPipeline`,
  `buildWeightedAlphaComplexHandle`) no longer build a GUDHI simplex tree. The
  fused and handle paths compute persistence with
  `src/geom/twist_persistence.hpp` instead of GUDHI's annotation-matrix
  cohomology: Z/2 and Z/p column reduction with clearing (Chen and Kerber,
  EuroCG 2011), with dimension 0 transcribed from GUDHI 3.11.0's union-find
  so that the essential bars keep GUDHI's order. The reducer takes any
  explicit filtered boundary; only alpha used it at this point (every
  simplicial persistence does since the entry above).
- Same output: same simplices, same order, same per-simplex vertex order, same
  value bits, and the same pairs in the same order.
  `test/alpha_oracle.test.mjs` checks sha256 digests recorded from an
  unmodified build of `feat/flat-abi` (6d655514) on 42 seeded inputs (affine
  ranks 0-3, hidden points, cubic/FCC/BCC lattices, cutoffs, +Infinity values,
  up to 10,000 points) on all four entry points and coefficient fields 2, 3, 5
  and 11 (46337 on the small inputs): 755 digests per run. Natively, the new
  builder is compared with a frozen copy of the old one on a shared
  triangulation, and the reducer and the order with GUDHI itself
  (`test/native/test_alpha_fast.cpp`, `test/native/test_alpha_persistence.cpp`).
- Behaviour change: input whose alpha values include NaN is refused on every
  alpha entry point. Such values come from finite input (weights near 1e200 on
  a cloud of extent 1e-100), and the simplex tree sorted them with a
  comparator that is then not a strict weak order, which is undefined
  behaviour; on the unmodified build the fused call on such a cloud once
  trapped with "memory access out of bounds".
- Measured 2026-10-05 (Apple M2 Ultra, load average 8-16 from other jobs;
  Node 24.4.0, release build, emsdk 4.0.15; GUDHI 3.12.0 Python with
  single-thread environment variables). Inputs: 10,000 and 100,000 points
  uniform in the unit cube (`alpha3d_*.bin`, float64), the same file on both
  sides. Python times `AlphaComplex(points, precision).create_simplex_tree()`,
  `compute_persistence(homology_coeff_field=2, persistence_dim_max=True)` and
  `persistence_intervals_in_dimension(0..2)`; ours times the API call only,
  with `Point3D[]` built outside the timer. Warmups, then 7 rounds (10k) or 5
  (100k) alternating which side goes first; two runs, min and median per run,
  in ms:

  | Call | 10,000 points (run 1; run 2) | 100,000 points (run 1; run 2) |
  |---|---|---|
  | GUDHI `precision='fast'` | 368 / 445; 398 / 407 | 6,733 / 7,656; 7,065 / 7,743 |
  | GUDHI `precision='safe'` | 579 / 677; 636 / 658 | 9,859 / 10,586; 9,491 / 10,287 |
  | `computeWeightedAlphaPipeline`, before | 422 / 453; 423 / 535 | 9,687 / 10,035; 9,994 / 10,380 |
  | `computeWeightedAlphaPipeline`, after | 114 / 125; 115 / 135 | 1,791 / 1,820; 1,774 / 1,833 |
  | `computeWeightedAlphaComplex`, before | 619 / 627; 628 / 636 | 9,315 / 9,701; 9,459 / 9,738 |
  | `computeWeightedAlphaComplex`, after | 400 / 406; 396 / 412 | 4,320 / 4,487; 4,499 / 4,564 |

  Diagrams, checked outside the timer: before and after are bit-identical.
  Against GUDHI, the finite pairs per dimension and the total persistence
  agree at 10,000 points (9,999 / 27,672 / 16,029; total persistence
  6.573412979997446 here, 6.573412979997537 'fast', 6.573412979997563
  'safe'). At 100,000 points the counts differ by one
  bar shorter than 1e-17: ours has an H2 bar of length 2.6e-18 that 'fast'
  does not, and 'safe' has an H1 bar of length 3.3e-19 that ours does not
  ('fast' and 'safe' differ from each other by both).
- Peak wasm memory of one call on a fresh module (linear memory grows in
  steps and never shrinks), 100,000 points: Pipeline and Handle 585.9 ->
  225.3 MiB, `computeWeightedAlphaComplex` 587.9 -> 326.8 MiB; 10,000 points:
  72.3 -> 23.4 MiB and 72.7 -> 35.1 MiB.
- WASM_HONESTY.md: rows "Alpha: bulk builder", "Alpha persistence" and
  "Alpha: NaN values"; the handle row now says alpha handles hold the bulk
  arrays; the Reproducibility row is corrected (3D lattices reproduced in
  6,000 calls each; exact duplicate points and cocircular input on the 2D path
  do not, which predates this change).

### Typed-array results, fused build + persistence, complex handles (2026-10-04)

- Every simplicial builder (Rips, Čech, weighted alpha, k-fold cover,
  ellipsoid-Rips, ellipsoid-Čech, wing, box) gains three forms:
  `compute*Flat` returns the complex as typed arrays (`.flat`: `vertices`
  Int32Array, `offsets` Uint32Array of length n + 1, `filtrations`
  Float64Array) and builds `.simplices` objects only on first read;
  `compute*Pipeline` builds the complex and its persistence in one wasm call
  and copies the complex out only with `{ withSimplices: true }`;
  `build*Handle` keeps the simplex tree in wasm (`persistence()`,
  `simplices()`, `dispose()`). Also `computePersistenceFlat`,
  `computeCubicalPersistenceFlat`, `computeCubicalPersistenceFromVertices2DFlat`
  and `complexHandleCount`: 28 public methods in all. The object methods are
  unchanged.
- Same output, bit for bit: identical simplices (order, per-simplex vertex
  order, values) and pairs against a build of the unmodified engine on 25
  complexes of 16,497 to 1,442,227 simplices and 6 cubical grids (fields Z/2
  and Z/3), and identical error messages on 123 invalid-input cases.
- Why: the object ABI crosses the JS/wasm boundary once per simplex and per
  vertex. One `buildFiltration`-style Rips build at 200 points (complete
  2-skeleton) made 27,884,192 JS-to-wasm calls; the fused call makes one. At
  that size the simplex tree takes 11 ms to build; timed phase by phase,
  `computeRipsComplex` took 1,659 ms, of which 1,374 ms was converting
  simplices into objects.
- Measured, this build against the unmodified engine (Apple M2 Ultra, Node
  24.4.0, 2 warmups + median of 7 runs, interleaved): Rips 2D n=200 complete:
  complex 1,533 -> 247 ms, complex + persistence 4,745 -> 1,089 ms fused,
  persistence of an existing complex 3,074 -> 1,393 ms from typed arrays and
  878 ms from a handle; Rips 2D n=1000, r=0.1: complex + persistence 314 ->
  60 ms; weighted alpha 3D n=10k: 1,317 -> 523 ms; Čech `sphere_3d`
  (150 points, r <= 0.5): 430 -> 201 ms. Cubical persistence: 1.1-1.4x.
- The fused and handle paths compute persistence on the builder's own simplex
  tree after lowering any face valued above one of its cofaces, which is the
  filtration `computePersistence` has always used (its rebuild with
  `insert_simplex_and_subfaces` does the same). `computeCechComplex` emits such
  faces at the one-ulp level; see WASM_HONESTY.md, "Čech: filtration
  monotonicity".
- Handles hold wasm memory until `dispose()` (or `using`). A
  `FinalizationRegistry` frees a forgotten handle only when the collector runs,
  and wasm memory never shrinks.
- The legacy builders now share their construction with the new forms
  (`extractSimplexData(build*Tree(...))`); their output is unchanged.
- `persistent_cohomology.wasm`: 1,297,581 -> 1,322,540 bytes.

### Numerical validation (2026-10-04)

- Exact GUDHI simplex handles replace filtration-value guesses in
  `getPersistentPairs`; 72 Python pair-identity comparisons cover ties and
  coefficient fields 2, 3 and 11.
- Expose Hera's relative-error tolerance without changing legacy raw exports.
- Add fresh Dionysus removal/reinsertion, Ellphi/SciPy/GEOS geometry,
  HomCloud volume, exhaustive filling-chain and rhomboidtiling reference checks.
- Validate volume filtration closure, dimension and duplicate births, including
  integer controls on empty input. Convex embedding remains a precondition.
- Document numerical contracts and add an optional manual fresh-oracle CI job.

### Fixed
Pre-production audit of 2026-09-26; each item is pinned by
`test/audit_regressions.test.mjs` or `test/native/test_kfold.cpp`.
- **C++ errors reached callers as "...computation failed: undefined".** The
  module is built with `-fwasm-exceptions`, so a C++ `throw` arrives in JS as a
  `WebAssembly.Exception` with no `.message`, and every wrapper formatted it as
  `undefined` (36 call sites). `scripts/build_ph.sh` now links with
  `-s EXPORT_EXCEPTION_HANDLING_HELPERS=1` and the wrapper decodes the
  exception with `getExceptionMessage` and frees it with
  `decrementExceptionRefcount`, so the `what()` text reaches the caller. Cost:
  `persistent_cohomology.wasm` grows from 1,217,003 to 1,288,039 bytes (the
  demangler). A `dist/` built without the helpers still loads; it reports that
  a C++ exception was thrown and could not be read.
- **k-fold cover of the Explorer's bundled sphere failed at k >= 4 in WASM and
  succeeded natively.** The 100 points lie on the unit sphere to ~1e-10, so the
  level sweep's double-precision lifted sites cannot resolve the order-4 cells.
  The sweep carried one candidate that is not a mosaic vertex (`{63,68,81,91}`)
  into level 4, and whether Geogram then reported it redundant depended on the
  last bit of the lifted coordinates: a native arm64 build contracts `a*b+c`
  into FMA and returned 4,010 simplices, the WASM build has no FMA and threw
  "degenerate input". The exact brute-force enumeration (exact in-sphere signs
  on the input points) gives 4,010 simplices and one fewer mosaic vertex than
  the sweep. The build now stops the sweep when a level reports a redundant
  site and decides with exact predicates: an exactly zero in-sphere sign means
  exactly cospherical input and is refused as before (unjittered lattices, the
  rectangle); otherwise the exact enumeration answers, reported through the new
  `diagnostics.usedExactFallback`; above 128 points the call throws with a
  message that says why. `test/native/run.sh` now compiles with
  `-ffp-contract=off` so the native suite sees the arithmetic the WASM has.
  Latency: k = 4 on the 100-point sphere takes about 5 s in Node (2 s native)
  because the exact path is O(n^5).
- **`coeffField` / `modulus` were not checked before crossing into WASM.** A
  non-prime field was rejected by C++ with the lost message; a non-integer such
  as `2.9` was silently truncated to `2` by the `int` conversion, and `NaN`
  became `0`. `computePersistence`, `computeBettiNumbers`, `computeBettiCurve`,
  `computeCubicalPersistence`, `computeCubicalPersistence2D` and the four
  Ripser methods now reject anything that is not a prime integer in the
  engine's range (GUDHI `[2, 46337]`, Ripser `[2, 251]`) with a
  `ValidationError`. The Ripser message used to say "prime" while only checking
  `>= 2`.
- **Non-finite input produced plausible-looking output.** A point without a
  `weight` gave a weighted alpha complex whose filtrations were all NaN; a NaN
  `x` returned a one-simplex complex; a NaN or infinite coordinate in
  `computeRipsComplex`, `computeRipsComplexManual`, `computeCechComplex`, the
  ellipsoid builders, `computeEuclideanWitnessComplex`,
  `computeKFoldCoverComplex` or the Ripser point methods silently left that
  point isolated. They now throw a `ValidationError` naming the index (for
  alpha, `points[i].weight must be a finite number ... pass weight: 0 for an
  unweighted alpha complex`). Distance matrices reject NaN only: `Infinity`
  still means "no edge". `computeBoxFiltration` and the wing builders already
  validated and are unchanged.
- **The npm tarball omitted the license files `THIRD_PARTY_LICENSES.md` points
  at.** `files` and the `prepare:release` tarball now include the Geogram, Hera
  and Ripser license and provenance files that the compiled binary embeds.

### Added
- **Rust persistence core** (`rust/tda-core`, `rust/tda-core-wasm`, shipped as
  `dist/rs/` and wrapped by `src/rust_core.ts`, also importable as
  `tda-wasm/rust_core`). A second, independent WebAssembly module built with
  wasm-bindgen (`npm run build:rust`, `scripts/build_rust.sh`):
  - `rustRipsPersistence` / `rustRipsPersistenceFromDistanceMatrix`:
    Vietoris–Rips persistence, H0 by union-find, higher dimensions by
    cohomology with clearing, implicit coboundaries and apparent/emergent
    pairs over a filtration refined by edge rank, edge collapse before H2
    and up (and for H1 when the plain reduction blows up), any prime field
    up to 251. Distances are computed in double precision in GUDHI's order,
    so diagrams are bit-identical to `computeRipsComplexPersistence`.
  - `rustCubicalPersistence2D` (T- and V-construction) and
    `rustCubicalPersistence3D` (T, any prime field up to 251): union-find
    with Alexander duality, and cohomology with oriented coboundaries for H1
    of volumes. Bit-identical to the GUDHI bitmap path at the same field.
  - `test/rust_core.test.mjs` checks exact equality against the GUDHI paths,
    the vendored Ripser path (through `Math.fround`) and committed GUDHI
    3.12 / ripser.py 0.6.15 / CubicalRipser 0.0.34 fixtures
    (`scripts/generate_rust_core_fixtures.py`); `cargo test` compares against
    a brute-force boundary-matrix reduction on random inputs.
  - Same-input timings against GUDHI, ripser.py and CubicalRipser
    (`tcripser` for the T-construction, `cripser` for V) in
    `benchmarks/rust_core/RESULTS.md`, timing only each library's own call.
    On those inputs no native library is faster than the Rust core in wasm;
    the smallest margin is against CubicalRipser on the large cubical inputs,
    1.9x by minimum (1024x1024 V-construction and 64^3 noise) and 1.8x by
    median (64^3 noise); against GUDHI RipsPersistence it is 3.7x to 19x.
  - CI builds and tests the crates (Rust 1.98.1, wasm-bindgen-cli 0.2.128,
    binaryen 132). `npm run build` now also needs those tools.
- **Commutative ladders: `tda-wasm/ladder`.** A new Rust engine (`ladder/`:
  crate `tda-ladder`, pure Rust, `forbid(unsafe_code)`, no runtime
  dependencies; crate `tda-ladder-wasm`, wasm-bindgen 0.2.128), built by
  `scripts/build_ladder.sh` into `dist/ladder/` and wrapped by
  `src/ladder.ts`. From a ladder filtration (each simplex's entry column in
  the lower and the upper row) it computes, over any GF(p): the exact
  indecomposable decomposition of `H_q` on CL(n) for n ≤ 4 — on CL(4) the
  multiplicities of all 76 indecomposables, 55 intervals and N1…N21, from the
  76 alternating zigzag courses of the Explorer's `cl4_courses.json`; CL(1)–
  CL(3) by extension by zero into CL(4) (fully faithful, so exact), with the
  summands reported on CL(n); and on CL(n) the
  source-sink interval approximation and its connected persistence diagram as
  a `topoLab.cpd.v1` record (Hiraoka–Nakashima–Obayashi–Xu, arXiv:2310.03649,
  Defs 3.16, 3.25, 4.5, 4.7). Everything is computed by zigzag persistence of
  subcomplexes — FastZigzag (Dey–Hou) ported to Rust over GF(p) with signed
  cones, reduced by cohomology with clearing — `n(n+1)/2` zigzags for all
  intervals of CL(n), 76 for CL(4); the decomposition is solved exactly and
  refused unless it is a non-negative integer vector. The record's 21 bricks
  split over GF(2) (19) and GF(3) (7), so the engine uses representatives
  certified to be bricks over every field. Oracles: dense homology
  representations, Hom-dimension decompositions, filtrations realizing given
  modules, Ripser row diagrams. See `docs/LADDER.md`; worked example
  `examples/ladder/rips_thinning_cpd.mjs`; timings
  `benchmarks/benchmark_ladder.mjs`. `npm run build` now also builds the
  ladder engine (Rust 1.98.1, the CI pin shared with `rust/`,
  `wasm32-unknown-unknown`, wasm-bindgen-cli
  0.2.128, optionally binaryen's wasm-opt); CI installs them.
- **Generated README API Reference.** `scripts/gen-api-reference.mjs` reads
  `src/persistent_cohomology.ts` with the TypeScript compiler API and emits the
  README's method reference: all **46** public methods of
  `GudhiPersistentCohomology`, grouped by capability, with signature, JSDoc
  summary, parameters, return type, and a pointer to the qualifying
  `WASM_HONESTY.md` row where one exists. `npm run docs:api` regenerates,
  `npm run docs:api:check` and `test/api_reference.test.mjs` fail when stale.
  The previous hand-written block omitted 8 public methods
  (`computeAlphaComplexPersistence`, `computeRipsComplexPersistence`, the four
  `computeRipsPersistenceRipser*` methods and the two
  `computeVolumeOptimalCycle*` methods) and listed 3 methods the wrapper does
  not have.
- **TypeDoc reference.** `npm run docs` builds a browsable API reference from
  the same JSDoc into `docs/api/` (gitignored, built on demand). Entry point is
  the public surface, `src/index.ts`. TypeDoc runs with
  `treatWarningsAsErrors`, so an unexported referenced type or a broken `@link`
  fails the build.
- **README usage examples for representative cycles and volume-optimal
  cycles**, the two surfaces a reader would not guess exist. The numbers in
  both are asserted by `test/readme_examples.test.mjs`, which runs the examples
  as written.

### Changed
- JSDoc added to the core result types (`PersistencePair`,
  `PersistenceDiagram`, `PersistenceResult`, `BettiNumbers`, `Simplex`,
  `Point3D.weight`, `AlphaComplexResult`), which previously carried trailing
  `//` comments that the generated reference could not see.
- **Docs honesty:** SPEC Node test count updated from 299 to **399** (45 suites,
  measured 2026-09-10). Native count noted as 252 static `TEST()` across 18
  binaries (was 219/15). WASM size wording softened to **last measured
  2026-09-05** pending a clean rebuild remeasure (no em++ in the audit
  environment). No publish/registry claims added.

### Added
- **Representative cycles on the Ripser path**: `computeRipsPersistenceRipserWithRepresentatives`
  and `...WithRepresentativesFromDistanceMatrix` take the existing inputs plus a
  dimension list and return, alongside the same diagram, a representative
  **cycle** for every finite pair in the requested dimensions — the simplices by
  vertex index, the Z/p coefficients, and the touched vertex set. For H1 that is
  the edges of a loop on the cloud, which is the object the Explorer can draw;
  the Rips path previously returned none. Back-ported by hand from upstream
  Ripser's `tight-representative-cycles` branch
  (`f5452008659775f4d8d7b57b60e3b11349b9bb90`, MIT + the same CONTRIBUTING
  enhancement clause) onto the vendored 2023 master pin, which the branch
  predates; every line is itemized in `third_party/ripser/README.md`. Not
  cocycles: the cocycle is what the cohomology reduction already holds and is
  nearly free, but it is a functional on chains with no polygon in it, so
  cycles are computed by a second, homology-side reduction of the boundary
  matrix over the columns the cohomology pass paired. Guaranteed and tested
  against the point cloud itself in `test/ripser_representatives.test.mjs`
  (noisy circle, ellipse, dogbone, sphere): the boundary vanishes over
  Z/modulus, every simplex has diameter <= the birth to single precision, the
  birth is attained and tight (the part strictly below it is no longer a
  cycle), and the returned pairs are bit-for-bit the pairs-only diagram — plus
  the geometry, winding number +-1 for the noisy circle's long bar, two simple
  loops around different holes for the dogbone, a closed triangle surface for
  the sphere's H2. NOT guaranteed: shortest, canonical, or a representative for
  an essential bar (upstream computes none). Measured overhead 1.03x-3.18x over
  the pairs-only call, worst where the barcode is cheapest
  (`benchmarks/benchmark_ripser_representatives.mjs`; table in
  `docs/RIPSER.md`). The pairs-only path is unchanged: `compute_barcodes()` and
  `compute_pairs()` in the vendored `ripser.cpp` are byte-identical and
  `test/ripser_differential.test.mjs` passes untouched.
- **Second zigzag backend, opt-in: `computeZigzagPersistenceFast` and
  `computeFilteredZigzagPersistenceFast`.** An implementation of the
  FastZigzag conversion (Dey and Hou, ESA 2022, arXiv:2204.11080, CC BY 4.0) in
  `src/geom/zigzag_fast.hpp`, written from the paper after reading Dionysus 2's
  `zigzag-cone.h` (BSD-3) as prior art (the read-back follows its value
  convention; no code copied): the zigzag is made non-repetitive, converted to
  one ordinary filtration of the cone over it, reduced over Z/2 with the
  Chen-Kerber twist, and read back as zigzag bars in the caller's own operation
  indices. Same input contract and same output shape as the shipped GUDHI pair,
  which is unchanged and remains the default. **Nothing is vendored and no
  licence obligation is added**: Dionysus 2 is modified BSD and was evaluated
  for vendoring, then rejected on fit rather than licence — its cone header is
  written over simplex vertex sets where this package's contract is explicit
  boundaries, its filtration containers want Boost.MultiIndex, and its reducer
  has the clearing optimisation commented out (`THIRD_PARTY_LICENSES.md`). FZZ
  carries no licence and was not used.
  **What it buys is shape-dependent and is not one number**
  (`docs/ZIGZAG_BACKEND.md` §5, measured on this machine): 2.23x-2.80x on the
  oscillating-radius shape at every size to 548,594 operations, 2.67x-3.10x
  insert-only — where it also beats `computePersistence` on the same filtration,
  219.5 ms against 275.1 ms at 144,659 simplices — and between 5.28x faster and
  5.8x slower on sliding windows, the large ones being the slow ones. That is
  why it is opt-in. Where the time goes is measured too: the top-dimensional
  block of the cone needs 74-1228 column additions per column on sliding windows
  against 8.8 insert-only, with no column ever exceeding 100 entries, so it is
  reduction steps rather than fill-in and a denser column representation would
  buy nothing; §5.7 names reducing the anti-transpose (cohomology) as the
  bounded experiment that could make it the default.
  Correctness: `test/zigzag_differential.test.mjs` now carries two index
  backends and two filtered backends and runs **all 33 of its assertions against
  every one of them** — the Betti oracle, the boundary-reversal test, the
  `computePersistence` comparison and both GUDHI documentation examples were
  pinned to `BACKENDS[0]` and now loop. 33 pass with no tolerance anywhere.
  `test/native/test_zigzag_fast.cpp` adds 10 native tests under ASan/UBSan,
  including a Z/2 Betti-number oracle checked at every operation of ten random
  zigzag filtrations. `benchmarks/benchmark_zigzag.mjs` now times both backends
  side by side and `benchmarks/benchmark_zigzag_memory.mjs` reports RSS growth
  per backend. WASM grew 10,772 bytes to 1,177,610.
- **Zigzag backend decision document, benchmark and differential harness**:
  `docs/ZIGZAG_BACKEND.md` records what the shipped GUDHI zigzag path does and
  costs (measured), why FZZ, HomCloud, RuCPD and giotto-ph cannot be used in
  this MIT product (their licence terms, quoted), the licence-safe options
  with Dionysus 2's licence as found in its repository, a recommendation, and
  the test any second backend must pass. `benchmarks/benchmark_zigzag.mjs`
  times the shipped path on sliding-window, oscillating-radius and insert-only
  zigzag filtrations from 2k to 590k operations (results in
  `benchmarks/benchmark_results_zigzag.json`). `test/zigzag_differential.test.mjs`
  pins, on the same generated filtrations (`test/fixtures/zigzag_filtrations.mjs`),
  the index and filtered entry points against each other, the alive-bar counts
  against Z/2 Betti numbers computed without persistence code, the insert-only
  case against `computePersistence`, and boundary-order independence; a second
  backend plugs into its `BACKENDS` list. No backend was changed.
- **Mapper instrument M1 + M2: `computeMapper` and the `topolab.mapper.v1`
  record**. Pure TypeScript under `src/mapper/` (no WASM, no link into
  `src/geom`; importable from the package root or as `tda-wasm/mapper`).
  Scalar lens (`coordinate` axis or a caller-supplied `user` channel), a
  one-dimensional cover of the lens range by N closed intervals with overlap
  fraction g in [0, 1) under a stated endpoint rule
  (`l = L / (1 + (N-1)(1-g))`, `hi_i = lo_{i+1} + g l`, last endpoint pinned
  to the range maximum), closed-interval pull-back, a named and replaceable
  clustering step (`threshold_components`: connected components of the
  epsilon graph, epsilon supplied, no default), and the nerve's 1-skeleton
  with deterministic node ids, sorted edges and shared-point weights. Two
  runs are byte-identical. Validation in the wrapper's style. 25 Node tests
  on hand-built toys (line to path, circle with height lens to one cycle,
  separated grids to two components, a point in an overlap joins its
  clusters, overlap 0 shares endpoints exactly) plus a seeded two-circles
  fixture (`test/fixtures/mapper/`, generator committed) pinned to two
  disjoint cycles, 24 nodes and 24 edges. Decisions the M0 sketch left open
  are recorded in `docs/MAPPER_RECORD.md`. Mapper is not persistent
  homology and the nerve depends on the cover and the clusterer; see
  `WASM_HONESTY.md`.

- **Mapper instrument M0 (SPEC + schema only)**: product framing and
  clean-room algorithm outline in `docs/MAPPER_INSTRUMENT.md` (Singh et al.;
  cubical cover; trivial + one clusterer later; MIT path under `src/mapper`;
  no KeplerMapper/tda-mapper code); standalone `topolab.mapper.v1` record
  shape in `docs/MAPPER_RECORD.md` plus types sketch `src/mapper/types.ts`;
  `src/mapper/README.md` pointer. No compute, WASM, or Explorer UI yet
  (M1/M2).

- **Volume-optimal cycles report the diagram, not every merge**: a merge whose
  (n-1)-face and absorbed n-cell share a filtration value is a zero-persistence
  pair and no longer emits a volume-optimal cycle (the merge itself stays in the
  tree, so longer-lived volumes are unchanged). On the `sphere_3d` fixture the
  API returned 507 "cycles", one per tetrahedron, where the diagram has one
  finite H2 pair; it now returns that one. Pinned against `computePersistence`
  in `test/volume_optimal.test.mjs`.

- **Volume-optimal cycle tests, HomCloud fixtures, and demo**: expanded native
  and Node unit coverage (empty/no-pair, tolerance, square, error paths);
  committed HomCloud JSON oracle fixtures under
  `test/fixtures/homcloud_volume_optimal/` plus
  `scripts/generate_homcloud_volume_fixtures.py` (external GPL HomCloud only —
  never vendored); always-on WASM↔fixture compare and skip-if-missing live
  HomCloud/PHTrees checks; `demos/volume_optimal_cycle_demo.html` visualizer
  and optional `demos/plot_volume_optimal_fixture.py`. See
  `docs/VOLUME_OPTIMAL_CYCLE.md` (squared-filtration caveat).

- **Volume-optimal cycles (experimental MVP)**: clean-room merge-tree /
  Alexander-duality inverse PH for (n-1)-homology on convex triangulations
  in R^n (Obayashi 2018 / arXiv:1712.05103 §5). New header
  `src/geom/volume_optimal_cycle.hpp`, WASM/TS
  `computeVolumeOptimalCycle` / `computeVolumeOptimalCyclesMergeTree`, design
  note `docs/VOLUME_OPTIMAL_CYCLE.md`. MIT only — no HomCloud code, no GPL LP
  solver. General-q L¹ LP and stable volumes (arXiv:2109.11711) are
  deferred. See WASM_HONESTY.md.

- **Weighted alpha complex filtration cutoff**: `computeWeightedAlphaComplex`
  (and the underlying `computeWeightedAlphaComplex3D` binding and
  `tdageom::weighted_alpha_complex_3d` header function) take an optional
  `maxSquaredRadius`. Alpha filtration values are squared radii, and
  near-degenerate input can otherwise emit a long tail of astronomically
  large values (the committed `sphere_3d` fixture reaches ~7.03e7 while its
  H2 void dies at ~0.9047), forcing every consumer to guard its own display
  axis. Simplices born after the bound are simply not emitted; the alpha
  filtration is monotone, so this can never drop a simplex without also
  keeping every one of its faces, and every finite persistence feature below
  the bound is unaffected. Same convention as `computeKFoldCoverComplex`'s
  `maxSquaredRadius` and the ellipsoid builders' `maxFiltration`: omitted or
  `Infinity` means unbounded (the default, bit-identical to every existing
  caller and recorded fixture), and an explicit non-positive or NaN value
  throws.
- Test and coverage hardening: an expanded C++ coverage driver adds
  intrinsic-dimension oracle checks (collinear/planar alpha complexes, a Cech
  tetrahedron closed-form birth, k-fold-cover-vs-alpha agreement at k=1, an
  ellipsoid-nerve-in-flag-complex containment check, and box-filtration grid
  arithmetic checks), and the coverage script now emits a first-party-only
  report (`report-all.txt` keeps the unfiltered one) with portable path
  equivalence in the annotated output. A new differential test
  (`test/rips_differential.test.mjs`) checks all four Rips entry points
  (native/manual builders, coordinate/distance-matrix inputs) against each
  other and against Euler-Poincare and barcode-counting invariants on
  tie-heavy integer clouds. `wing.test.mjs` gained `maxEps` validation
  coverage, and `wrapper_error_paths.test.mjs` gained a case asserting that a
  WASM allocation failure keeps its method-specific error message across every
  wrapper method that allocates Emscripten vectors.
- Release builds now strip local checkout paths from the compiled WASM via
  `-ffile-prefix-map` (upstream assertion/error strings otherwise embed the
  maintainer's or CI runner's absolute path), and the build manifest records a
  `gudhi_version` string instead of the machine-specific
  `gudhi_include_dir` path.
- **2D vertex cubical persistence**
  (`computeCubicalPersistenceFromVertices2D`): an original C++17 V-filtration
  implementation over F₂, compiled to WebAssembly. It computes H₀ with a
  primal union-find and H₁ with a planar-dual union-find plus cross-pruning,
  returns only positive-length intervals, and accepts arrays or
  `Float64Array`. The existing GUDHI cubical API remains the distinct
  top-dimensional-cell (T-filtration) path. Native sanitizer tests include a
  threshold Betti oracle based on connected components and Euler
  characteristic; WASM tests cover exact barcodes, typed arrays, packaging,
  validation, and repeated-call memory. This phase does not include the
  paper's 3D reduction or generated lookup tables.
- **Rips-type ellipsoid complex** (`computeEllipsoidRipsComplex`), implementing
  arXiv:2408.11450 (Canova, Kališnik, Moser, Rieck, Žegarac). Each point gets an
  anisotropic ellipsoid oriented by a local PCA frame; an edge appears when two
  ellipsoids first touch; higher simplices come from flag expansion. New
  permissive geometry in `src/geom/ellipsoid_complex.hpp` (namespace `tdageom`,
  header-only, C++17). Ambient dimension 2 and 3 only — higher dimensions throw
  with an explicit message rather than degrading. Experimental.

  This is a **flag complex, not a nerve**, which is what the paper builds and
  says it builds (Def. 2.2). A simplex enters when its vertices' ellipsoids
  intersect *pairwise*, which is strictly weaker than sharing a common point, so
  no nerve lemma applies. The paper's §2.1 considers the Čech-like nerve variant
  and rejects it as too expensive; that construction ships separately as
  `computeEllipsoidCechComplex` (see below) and the two must not be conflated.
  `FR-6` in SPEC.md now makes mislabelling either a spec violation.

  Semi-axes come either from a fixed tangent-to-normal ratio `q >= 1` with
  tangent dimension `d - 1` (paper §2.1) or from the normalized local singular
  values with a 1e-4 floor (Appendix 8.1, selected with `axesMode: 'pca'`).
  Filtration values are **twice** the birth radius — the Rips-comparable scale,
  matching the reference implementation's own conversion — so `axesMode: 1`
  reproduces the Rips filtration bit for bit, verified both natively and through
  WASM against GUDHI `Rips_complex`.
- **Ellipsoidal Čech complex** (`computeEllipsoidCechComplex`), implementing
  arXiv:2606.01548 (Giunti, Hill, Ye). New permissive geometry in
  `src/geom/ellipsoid_cech.hpp` (namespace `tdageom`, header-only, C++17).
  Ambient dimension 2 and 3 only; `maxSimplexDimension` at most 15. Experimental.

  This one **is a nerve**, and unlike the row above the label is earned rather
  than avoided. Ellipsoids are convex, so every subfamily intersection is convex
  and hence empty or contractible; a cover whose finite intersections are all
  contractible is a good cover and the nerve lemma applies to it; the complex
  built here is by definition that nerve; and growing the radius induces the
  inclusions, so the statement holds at every scale and the persistence of the
  filtration is the persistence of the growing union of ellipsoids. A simplex
  enters when the ellipsoids of *all* its vertices share a common point, which is
  strictly stronger than the pairwise condition the Rips-type builder uses.
  `FR-6` in SPEC.md now carries the labelled inventory of both.

  It uses the **same ellipsoids** as `computeEllipsoidRipsComplex` — same
  local-PCA fitting, same options, same `2 * radius` filtration convention — so
  the two are directly comparable value for value, and the 1-skeletons are
  bit-identical because the minimal intersection radius of a pair *is* the
  pairwise touch radius. From dimension 2 up the nerve is a subcomplex of the
  flag complex and every shared simplex is born no earlier in it. Note that
  `computeCechComplex` emits the radius rather than twice it, so comparisons
  against that builder halve these values.

  Birth times are per-simplex minimal intersection radii, solved through the
  paper's Lagrangian dual with a **two-sided certificate**: any point is a
  feasibility witness bounding the radius above, and any weight vector in the
  probability simplex is an infeasibility witness bounding it below through
  convex duality (Eq. 4). Both bounds hold at every iterate, so the enclosure is
  correct whatever the optimizer does and only its width depends on convergence;
  the tolerance is a certified relative error, defaulting to 1e-10. Families
  larger than `d + 1` are reduced with the paper's own LP-type
  combinatorial-dimension bound (Prop. 2.18).

  Oracles, measured rather than asserted: the paper's printed Section 2.4
  counterexample (stated MIR "approximately 4.87") comes out 4.870561397481 and
  is confirmed by an independent bracket to the same 12 digits — an example that
  exists in the paper to show MIR is *not* the minimal enclosing ellipsoid, so
  reproducing it also pins that we did not take that shortcut. Equal unit balls
  agree with Welzl minimum enclosing balls to 4.3e-16 and the whole complex with
  `computeCechComplex` to 3.0e-16, simplex for simplex. Two-ellipsoid families
  agree with `ellipsoid_pair_birth` to 1.7e-14. Every simplex of a real complex
  passes an independent primal verifier (log-sum-exp Newton, sharing no
  optimizer with the shipped dual solver) at r*(1 ± 1e-6) in both directions.
  19 native tests in `test/native/test_ellipsoid_cech.cpp`.

  What the nerve buys over the flag complex is a property of the cloud, not a
  constant, and both ends are pinned. On `noisy_circle_2d` the H1 loop is born at
  the same value in both and dies at 3.585 instead of 2.459 (lifetime 3.3067
  against 2.1810); over all 34,220 triangles the nerve/flag birth ratio has
  median 1.000000, p99 1.3428 and maximum 1.5219. On `ellipse_2d` the same
  comparison gains 1.2%. Neither number should be quoted as general.
- `npm run test:ellipsoid-cech`.
- `computeEllipsoidGeometry` returns the fitted ellipsoids (centre, orthonormal
  frame, semi-axis profile) for renderers, from the same fit the complex uses.
- `EllipsoidAxesMode` and `EllipsoidGeometry` public types; `npm run
  test:ellipsoid`; `benchmarks/benchmark_ellipsoid.mjs` and
  `benchmarks/RESULTS_ELLIPSOID.md`.
- 2D curvature-adaptive **wing complex** (`src/geom/wing_complex.hpp`,
  `computeWingComplex`): written from Weng–Zhao, AIMS
  Mathematics 11(1):785–809, 2026, doi:10.3934/math.2026034. Flag complex
  (Rips-type), never a nerve. Pair births are analytic via homothety 2×2
  solves. Native oracles in `test/native/test_wing.cpp`. Theorem 2 case 1
  is a paper erratum (region birth +∞ in the T2.1 box; asserted, not a
  code bug). `points2d` rejects non-finite coordinates at both the C++
  entry and the TS wrapper.
- `computeWingGeometry`: the wings the wing complex was built from, for
  renderers that want to draw them. Per input point it returns the sample
  point, the unit normal α the builder used, where that normal came from
  (`'supplied'`, `'osculating'`, `'tangent'`), the fitted osculating radius,
  the kNN length scale the |κ| clamp compares it against, and the six
  unit-scale offsets of the concave hexagon in outline order A, B, C, D, C',
  B'. At scale ε the polygon is `point + ε * outline[v]`, so the record plus
  (q, θ, ε) rebuilds the wing exactly, with no further estimation. New public
  types `WingGeometry` and `WingNormalSource`.

  This closes a real honesty gap rather than adding a convenience. In `k`
  mode the builder *estimates* the normals and never used to return them, so
  a renderer had to re-estimate — and a wing IS its normal, so a re-estimated
  normal draws a different wing than the one whose birth is on the barcode.
  The estimator was therefore factored out of the builder into a single
  shared path (`estimate_wing_normal_fits` → `resolve_wing_normals`), of which
  `resolve_wing_vertices` (the builder's call) and `wing_geometry` are both
  projections; the outline offsets come from `detail_wing::unit_wing`, the
  same function the birth solver intersects. No second copy exists that could
  drift.

  Pinned property: feeding the returned normals back in as `normalsOrK`
  reproduces the `k`-mode complex **bit for bit** — same simplices, same
  order, same filtration doubles. Natively over 4 clouds × 2 k × 9 (q,θ)
  combinations, and through WASM on `noisy_circle_2d`, `ellipse_2d`,
  `dogbone_2d` and a unit circle. Both documented degenerate paths are pinned
  too: a singular circle fit on collinear input (radius `Infinity`), and a
  radius-1e7 arc where the fit succeeds and the |κ| clamp fires anyway
  (radius finite, above 1e6 times the kNN scale).

  What it does not do is make an estimated normal trustworthy. The failure
  modes the source paper never addresses — inflection flips α, noise can
  reverse a wing, and `k` has to sit between the noise and feature scales —
  are documented on the new type, and `normalSource`, `curvatureRadius` and
  `neighborhoodScale` are there so a caller can see which wings came from the
  fallback and how close the rest came to it.
- **Box filtration** (`src/geom/box_filtration.hpp`, `computeBoxFiltration`):
  written from Alvarado, Gupta and Krishnamoorthy, *Box
  Filtration*, arXiv:2404.05859. Each point starts as a degenerate box and
  grows in steps of π inside the l∞ ball of radius `j·π` around itself, by the
  paper's growth rule; simplices are born when their boxes first intersect.
  2D and 3D, point cover, unweighted. The repository the paper advertises
  (`github.com/pragup/Box-Filteration`) is deleted — 404 via the GitHub API,
  last Wayback capture 2025-03-18, no LICENSE file — so nothing was ported.
  Experimental.

  **This one is a nerve**, not a Rips-type stand-in like the ellipsoid and
  wing complexes: axis-aligned boxes have the Helly property axiswise, so a
  family that intersects pairwise already shares a common point (the paper's
  Lemma 2.24, proved by intersecting intervals axis by axis). The flag complex
  of the box-intersection graph therefore *is* the nerve, with the full nerve
  lemma behind it. Guarantee label: **"nerve (= flag, by Helly for boxes);
  step-quantized filtration"**. `FR-6` in SPEC.md now makes downgrading that
  label a spec violation, just as inflating the other two is.

  **Filtration values are exactly the grid `{0, π, ..., mπ}`.** That is the
  construction, not a rounding artefact, and it changes how diagrams should be
  read: a one-step bar means "born and died between two consecutive grid
  values", π is a resolution the caller chooses, and diagrams computed at
  different π are not comparable bar for bar. Documented in the wrapper's
  docstring, WASM_HONESTY.md and README, and pinned in both test suites.

  **No LP solver ships, and none is needed.** The paper solves a linear
  program per box per step. Two findings, both pinned in the native suite.
  The program does *not* separate per coordinate — the l∞ term of Eq. (1)
  makes covering a point an AND across axes, and the counterexample is a pivot
  box at the origin with one point at (1,1) and α = 0.6, where the joint
  optimum is no growth at cost 0.6 while a per-axis reading grows fully at
  cost 0.8. But the coupled objective is submodular and L♮-convex in the 2n
  growth variables, so steepest descent over the 2^(2n) subset directions is a
  global-optimality certificate (63 directions in 3D) and each line search is
  closed form. An exact zero-cost widening pass then replaces the paper's
  binary search for the largest optimal box (tolerance 0.1, `O(log(mnπ))`
  extra solves per step), which is why the paper's faster k-optimal variant is
  not implemented.

  Deterministic bit for bit on all input, degenerate included: integer step
  logic, closed-form interval arithmetic, and exact interval-overlap tests
  with no epsilon. Duplicate points are **accepted** and connect at 0, unlike
  `computeKFoldCoverComplex`, which throws on them — a duplicate breaks the
  order-k mosaic, whereas here it is two cover elements that always coincide.

  Oracles are all written here, since none survives: brute-force enumeration
  of the vertices of the growth program's hyperplane arrangement, the α = 0
  and α = 1 closed forms, an independent all-subset nerve simulator that never
  uses the Helly shortcut, and a direct check of Lemma 2.24 on random box
  families (`test/native/test_box.cpp`, 16 tests under ASan/UBSan).
  `test/box.test.mjs` re-checks the nerve property through WASM and pins the
  canonical datasets: `noisy_circle_2d` gives exactly one H1 loop, and
  `dogbone_2d` gives the same three features Rips, ellipsoid-Rips and wing
  find, at 2, 2 and 1 steps.
- `BoxFiltrationResult`, `BoxFiltrationDiagnostics` and `BoxExtent` public
  types. `includeBoxes` returns every box at every step for renderers;
  `diagnostics.iterationCapHits` must be 0.
- **k-fold cover (multicover) complex** — `computeKFoldCoverComplex(points, k,
  maxSquaredRadius?, maxSimplexDimension?)`, backed by the new
  `src/geom/kfold_cover.hpp`. This is the order-k Delaunay mosaic filtered by
  the squared radius function, and its persistence equals the multicover
  persistence of `Cover_k(X, r) = {x : |B(x, r) ∩ X| ≥ k}` **exactly** — the
  "Almost Nerve" lemma of Edelsbrunner and Osang, *The Multi-cover Persistence
  of Euclidean Balls* (SoCG 2018, LIPIcs 99:34; DCG 65 (2021) 1296–1313).
  It is the one construction here that carries no approximation tag; the
  guarantee label is **"exact (order-k Delaunay nerve)"**. `k = 1` reproduces
  the alpha complex simplex for simplex and value for value.

  Implemented from the papers, not from the CGAL-bound reference
  implementation: the combinatorics follow Edelsbrunner and Osang, *A Simple
  Algorithm for Higher-order Delaunay Mosaics and Alpha Shapes*
  (arXiv:2011.03617) Algorithm 1 — one order-1 **weighted** Delaunay
  triangulation per level over the vendored Geogram PSM, Lemma 3 to identify
  first-generation cells, Lemma 2 to recover the rhomboid, Theorem 5 to
  complete each later level's vertex set. Radii follow the same paper's
  Section 6: rhomboids of equal radius form intervals whose maximum has
  R² = the squared circumradius of `A_on`, so sweeping by decreasing dimension
  settles a whole interval per circumsphere. No CGAL and no 4-dimensional
  triangulation is involved.

  Generically the mosaic is not simplicial for k ≥ 2 in 3D; each generation-2
  octahedron is split along a main diagonal, with the new simplices carrying
  the cell's own radius, so every sublevel set is a subdivision of the
  mosaic's rather than a different space.

  Scope: 3D, unweighted points, full affine rank. Weighted input throws —
  the level-by-level vertex discovery rests on Theorem 5, which does not hold
  for weighted points. The full (r, k) bifiltration and the half-integer
  (slab) slices are out of scope for a one-parameter engine.

  Vertex ids in the result index into the returned `mosaicVertices`, not into
  `points`: a mosaic vertex stands for a k-subset of the input.

- Degeneracy policy for the k-fold cover, whose flagship inputs (close-packed
  lattices) are degenerate by construction. Triangulation combinatorics stay
  exact; the interval-structure side tests are signs and are decided exactly
  (a degree-6 circumcentre-side polynomial with a Geogram `expansion_nt`
  fallback inside the floating-point guard); radius *values* are doubles, and
  squared radii above `4 · (bounding-box diagonal)²` are emitted as
  `+Infinity` and counted in `diagnostics.clampedCells`. Near-degenerate
  quadruples on lattice-like input have mathematically genuine but
  astronomically large circumspheres (radius ~ 1/sagitta) whose double value
  carries no usable digits, and beyond `r = 2·diam(X)` the k-fold cover is
  already a single contractible blob.

- `regular_triangulation_3d_real_weights` in `src/geom/regular_triangulation.hpp`,
  the existing Geogram BPOW path with the weight-sign guard lifted, for the
  non-positive vertex weights of Algorithm 1. The existing entry point and its
  fixtures are unchanged.

### Changed
- The birth-radius solver does **not** use the paper's nested
  outer-bisection-on-r with an inner minimization, and the reason is an identity
  rather than a preference: the Gilitschenski-Hanebeck test function of Prop. 3.1
  factors as `K(s; r) = 1 - g(s)/r²`, so the whole r dependence is a scalar and
  `max_s g(s)` yields the birth radius in closed form. What remains is one 1-D
  concave maximization, solved as a bracketed root-find on the analytic
  derivative and warm-started from the exact maximizer for proportional shapes
  (which is why the isotropic case needs no iteration at all and lands on Rips
  exactly). Two consequences: accuracy is bounded by double-precision rounding
  instead of the reference's 1e-3 bisection tolerance, and `solver_tolerance` is
  a *certified* relative error on the radius, read off a two-sided enclosure
  (secant below, tangent above) that concavity supplies for free.

  The K-function is implemented too, in the joint eigenbasis of the shape pair,
  as the verifier of the tests; it is not the shipped path. (A nested bisection
  that followed the reference's `find_intersection_radius` was added beside it
  for one differential test and deleted on 2026-10-10.)
- Candidate pairs are pruned by a rigorous lower bound on the birth from the
  projection-support argument, which reduces exactly to the Rips condition for
  balls. With a cutoff it skips most solves outright: at 300 points in 3D,
  `maxFiltration = 0.5` takes the pair phase from 89.9 ms to 1.35 ms.
- **k-fold cover: coincident and exactly cospherical input is now rejected**,
  which is what README and the TS docstring already promised. `prepare_points`
  only checked affine rank, so a duplicated point (rank still 3) went through:
  Geogram marked one copy redundant and the level sweep labelled the mosaic with
  the survivor. Duplicates now throw by index, and a redundant order-j site —
  which is what an exact rectangle produces at j = 2, and what an integer grid or
  an unjittered close packing produces from k = 2 on — aborts the build with the
  offending subset in the message instead of dropping a mosaic vertex.
- **k-fold cover: the output is a pure function of the input**, cospherical
  input included. Geogram's BRIO insertion order is drawn from
  `std::random_device` and its point-location walk starts from a tetrahedron
  picked with a process-global RNG that advances between calls, so on
  cospherical sites two calls could pick different (equally valid) regular
  triangulations — on exactly the lattices this family exists for.
  `regular_triangulation_3d_real_weights` now hands Geogram its own Morton
  insertion order with `set_reorder(false)` and resets Geogram's RNG.
  Measured cost: +3% on the whole fixture suite (Morton keeps the spatial
  locality BRIO was there for; dropping BRIO outright would have cost 1.9x on a
  uniform 60k cloud and 4.6x on a lexicographically ordered 30³ grid). The
  weighted-alpha entry point is untouched and keeps Geogram's order.
  Two-call bit-equality is now pinned natively and through WASM. This complex is
  the exception to the Reproducibility row of WASM_HONESTY.md.
- **k-fold cover: `diagnostics.clampedCells` now counts the cells it claims to
  count.** It was incremented once per interval maximum whose circumsphere
  exceeded the bound; equal-radius rhomboids come in intervals, so the number
  under-reported the cells that actually came out `+Infinity` (n = 40 at k = 1:
  6 reported for 22 infinite cells). It is now counted at emission, over all
  radii, and at k = 1 it equals the number of non-finite simplices exactly.
- **k-fold cover: `maxSquaredRadius` is an optional positive cutoff.** The TS
  wrapper previously mapped any non-finite value to the C++ "no bound" sentinel
  and passed a finite `0` straight through, so `computeKFoldCoverComplex(pts, 1,
  0)` returned the FULL complex through WASM while the C++ header returned
  almost nothing for the same argument. A non-positive cutoff now throws ("Max
  squared radius must be positive"), matching `computeEllipsoidRipsComplex`'s
  `maxFiltration`; omitting the argument means unbounded. The binding-level
  sentinel is unchanged.
- k-fold cover diagnostics cross the embind boundary as `std::size_t` rather
  than being `static_cast<int>`, so a large mosaic cannot wrap them silently.
- `dist/persistent_cohomology.wasm` grew from 846,659 to 984,521 bytes.
- Native suite 78 → 168 tests, Node suite 180 → 220.

### Notes on verification
- **The ellipsoid fixtures are deliberately not bit-exact**, unlike every other
  `src/geom/` path. There is no CGAL-backed predecessor to record, and pinning an
  iterative solver bit for bit across compilers is neither achievable nor
  meaningful. The policy, written out in `test/native/gen_ellipsoid_fixture.py`:
  the primary gate is a verifier that pins no iterative internals — for each of
  2232 fixture edges with claimed birth `r*`, an independent high-iteration
  K-function evaluation must satisfy `min_s K(s; r*-δ) < 0 <= min_s K(s; r*+δ)`
  (2232/2232 confirmed) — backed by agreement with t-uda/ellphi 0.1.2 (MIT) to
  1.4e-13 relative and with the paper's own reference to within that reference's
  1e-3 tolerance. Fitted shape matrices *are* pinned tightly (1e-11), because
  fitting is plain arithmetic and is where a convention mismatch would hide.
- **Nothing is vendored.** `t-uda/ellphi` is MIT and was evaluated for vendoring;
  the decision and its reasoning are recorded in THIRD_PARTY_LICENSES.md.
  `a-zeg/ellipsoids` carries no licence at all and is used only as an external
  oracle, run out of tree to record fixture numbers; the implementation here is
  written from the paper with its propositions cited at each step. (Until
  2026-10-10 the tests also had a helper that followed its
  `find_intersection_radius`; see the entry of that date.)
- Two bugs the tests caught before shipping, both worth knowing about: the
  closed-form 2×2 eigensolve picked the wrong axis when the local covariance was
  already diagonal (axis-aligned data), and the pruning bound used the
  ellipsoid's radius along the centre direction where the separation argument
  needs the width of its *projection*. Those two quantities coincide only for
  balls, so the bound was silently over-pruning anisotropic pairs.
### Testing
- 16 native tests in `test/native/test_kfold.cpp` (ASan/UBSan, ~25 s) and 8 JS
  tests in `test/kfold.test.mjs`. Oracles, in increasing order of
  independence: the alpha complex at k = 1; an exhaustive brute force over all
  quadruples with exact in-sphere signs at n ≤ 25; and
  `test/native/kfold_fixture.txt`, generated by `test/native/gen_kfold_fixture.py`
  from the CGAL-backed `geoo89/rhomboidtiling` reference (a fixture generator
  only — never vendored, never linked, never transcribed).

  Mosaic cell counts match that oracle **exactly** on every case, including
  346,203 (FCC) and 352,705 (HCP) cells at n = 512, k = 4. Radii agree to
  ≤ 3e-13 relative on uniform-random clouds and ≤ 9e-9 on jittered close
  packings, the latter being the price of double-precision circumspheres where
  the oracle uses exact arithmetic.

- Recorded as a regression guard: enumerating candidate 4-rhomboids from the
  **order-1 Delaunay neighbour graph** — the obvious cheap pruning — is exact at
  k = 1 and badly incomplete from k = 2 on. Measured coverage of the true
  4-rhomboid set on uniform random clouds (n = 40, 80): 100% at k = 1, 35% at
  k = 2, 16% at k = 3, 9% at k = 4. A quadruple whose circumsphere holds m > 0
  points is Delaunay for `X` minus those m points, not for `X`, so nothing makes
  its four points pairwise Del_1-adjacent.

- Flagship demo test: the FCC-vs-HCP discrimination of
  Osang–Edelsbrunner–Saadatfar (*Soft Matter* 17 (2021) 9107–9115) reproduces
  through this builder on jittered n = 512 close packings at k = 4. Per sphere,
  in squared-radius coordinates: feature A = (0.375, 0.667) is **0.000** in FCC
  and **0.574** in HCP; feature B = (0.375, 0.750) is **1.338** in FCC and
  **0.764** in HCP — a ratio of 1.75 : 1.

- The exact-arithmetic side test is now exercised **inside a real mosaic**, not
  only as an isolated predicate: on a cloud whose Delaunay tetrahedron has its
  circumcentre exactly on the plane of one face (a north pole plus three points
  on the equator of the unit sphere), `diagnostics.exactSignFallbacks > 0` and
  the build still matches the alpha complex at k = 1 and the brute-force builder
  at k = 2 and k = 3. The jittered FCC/HCP fixtures do **not** reach that branch
  (measured: 0 fallbacks on every fixture case, `fcc512_k4` included), so a
  constructed tie is the only way to cover it.
- The tie itself (side value exactly zero, i.e. the point lies ON the
  circumsphere of the other three) is a free choice, not a bug: it forces the
  circumsphere of `A_on \ {a}` to coincide with the circumsphere of `A_on`, so
  both readings satisfy the hypothesis of EO'20 Lemma 7 and the equal-radius
  family is larger than one interval. Measured, not argued: recompiling the two
  side tests with the strict convention (`> 0` instead of `>= 0`) leaves the
  whole stream — vertices, simplices and all radii to 17 digits, k = 1, 2, 3 —
  bit-identical on that tie cloud.
- The clamp's own comparison against the alpha complex is no longer skipped by
  accident: `|inf - finite| / inf` is NaN and `std::max` swallowed it, so the
  clamped cells of the k = 1 cross-check were silently ignored. They are now
  compared explicitly (every clamped cell must be one the alpha complex puts
  above the bound; 22 of them on the n = 40 cloud).

### Fixed
- **CORRECTNESS: cubical (T-construction) axis order on non-square grids.**
  `computeCubicalPersistence2D`, `computeCubicalComplex2D` and
  `computeCubicalComplex3D` handed GUDHI's `Bitmap_cubical_complex` its extents
  as `{height, width}` / `{depth, height, width}`. GUDHI reads the flat
  top-cell array with `sizes[0]` varying fastest
  (`Bitmap_cubical_complex_base<T>::set_up_containers` leaves
  `multipliers[0] == 1`, gudhi/Bitmap_cubical_complex_base.h:564-576, and
  `Top_dimensional_cells_iterator::operator++` advances `counter[0]` first,
  same header lines 325-338), and every caller passes row-major data (x
  fastest), so the correct extents are `{width, height}` and
  `{width, height, depth}`. The old order was **not** a transpose: it read the
  array with the wrong stride. On a square grid that came out as an exact
  transpose of the picture, and a transpose is a cellular isomorphism, so the
  diagram was unaffected — which is why no existing test caught it. On any
  non-square grid the image was scrambled and the answer was simply wrong.
  Measured on an 11x9 two-hole image whose true diagram is H0 (0, inf) plus
  H1 (0, 1) twice: the old code reported nine H0 classes and no H1 class, and
  seven H0 classes and no H1 class for the same image transposed — it
  disagreed with itself about the same picture. Both are correct now.
  - Unaffected: the general `computeCubicalPersistence(dimensions, values)`
    and `computeCubicalComplex(dimensions, values)` bindings, which pass the
    caller's vector through unchanged; and
    `computeCubicalPersistenceFromVertices2D` (the V-construction), which
    never touched GUDHI's bitmap and is bit-for-bit identical, pinned by
    frozen non-square diagrams in `test/cubical_axes.test.mjs`.
  - Unchanged for square input: T-construction diagrams on square images are
    bit-for-bit what they were, also pinned by frozen baselines, so nothing
    silently moves for an existing caller who was on square grids.
  - No recorded fixture or published number changed: every cubical example,
    test and benchmark in the tree used square grids.
  - **User-visible metadata change:** `CubicalComplexResult.dimensions` from
    the `*2D` / `*3D` convenience methods now reports `[width, height]` and
    `[width, height, depth]` instead of the reverse, so that it names the
    bitmap that was actually built. Square input is unaffected.
  - New oracles: an independent F2 boundary-matrix reduction over the
    T-construction, written from the definition and sharing no code with the
    engine, in `test/cubical_axes.test.mjs` (10 tests) and
    `test/native/test_cubical_axes.cpp` (6 tests under ASan/UBSan, which also
    pins GUDHI's own bitmap convention so an upstream layout change would fail
    loudly). `test/native/run.sh` now locates GUDHI and Boost headers for the
    tests that need them, and skips those tests loudly if they are absent.
- A mosaic cell whose vertex lookup failed was still emitted with the vertices
  that *had* been found, so a tetrahedron could come out as a triangle carrying
  the cell's radius and the result would not be a subdivision of the mosaic. The
  whole cell is now skipped, as the octahedron branch already did. The lookup
  cannot fail for a complete face poset — `interval_anomalies` counts it and must
  be 0 — but "cannot happen" is not a reason to corrupt the output when it does.
- `validate_k` compares `k > n - 3` instead of `k + 3 > n`, so
  `kfold_cover_complex_3d(pts, INT_MAX)` throws instead of overflowing a signed
  int (UBSan would have flagged it; the JS wrapper validated `k` first, the
  header did not).
- The `|A_on| = 3` side test does not use `GEO::PCK::dot_3d`: in the vendored
  Geogram PSM that entry point filters with `det_3d_filter()`, which evaluates
  the 3×3 determinant `|p0 p1 p2|` rather than the dot product of differences,
  so it returns the wrong sign whenever the filter succeeds (only its exact
  fallback `dot_3d_exact()` is correct). `src/geom/kfold_cover.hpp` computes
  that sign itself, with an exact fallback.

## [0.2.0] - 2026-08-28 (version set; not tagged, released or published)

Minor bump: the license change is a breaking change for consumers who relied on
the GPL terms, and pre-1.0 the repo's convention is a minor bump for that.

### Changed
- **License: GPL-3.0-or-later → MIT.** CGAL has been removed entirely — from
  the alpha, Čech, bottleneck *and* witness paths. No CGAL header is included
  or compiled, and the build no longer accepts a `CGAL_INCLUDE_DIR`. The
  weighted (regular) triangulation now comes from the vendored, BSD-3-Clause
  [Geogram Delaunay PSM](https://github.com/BrunoLevy/geogram.psm.Delaunay)
  (`third_party/geogram_delaunay`), and the remaining geometry — min
  enclosing balls (Welzl), weighted alpha filtration values, Čech complex,
  an exact bottleneck distance, farthest-point subsampling and the weak
  witness complex — is MIT code in `src/geom/` (the subsampling and the
  witness enumeration ported from GUDHI 3.11.0, MIT; see the next item),
  developed test-first against the previous CGAL-backed binary as oracle
  (identical simplices,
  filtration values agreeing to ~3e-10 relative; 78 native tests under
  ASan/UBSan plus the full JS suite).
- The Euclidean weak witness complex is now `src/geom/witness_complex.hpp`, a
  transcription of GUDHI 3.11.0's `Witness_complex` enumeration onto flat
  coordinates (source headers cited in the file), driven by the
  farthest-point subsampling in `src/geom/sampling.hpp`. Output is unchanged:
  495 differential configurations against the CGAL build — ambient dimension
  1-4, 12-120 points, 3-15 landmarks, relaxation 0-5, dimension caps 1-3,
  integer grids and lattices where every squared distance is an exact tie, and
  duplicate-heavy clouds — produce identical simplex lists, ordering and
  filtration values.
- `computeBottleneckDistance` is now always exact; the `epsilon`
  approximation parameter is accepted but ignored (an exact result satisfies
  any requested tolerance).
- Degenerate weighted-alpha inputs (coplanar, collinear, coincident, fewer
  than 4 points) are handled by dedicated lower-dimensional code paths
  (Geogram `BPOW2d`, a 1D regular triangulation, max-weight vertex),
  matching the previous CGAL behavior.
- The default `computeWassersteinDistance` and
  `computeWassersteinDistanceForDimension` methods now use the selectively
  vendored Hera auction solver for optimal-transport matching. The former
  one-sided approximation remains available through explicitly named
  `computeWassersteinDistanceGreedy` and
  `computeWassersteinDistanceForDimensionGreedy` methods.
- The legacy Wasserstein fixture goldens did not change: q=1 remains `0.3`
  (change `0`) and q=2 remains `sqrt(0.03)` (change `0`) because its greedy
  matching was already optimal. A new adversarial fixture distinguishes the
  algorithms: Hera `4` vs greedy `6` for q=1 (difference `2`), and Hera
  `sqrt(10)` vs greedy `sqrt(26)` for q=2 (difference
  `1.936741853424405`).
- The default point-cloud and distance-matrix Rips methods now instantiate
  GUDHI 3.11.0 `Rips_complex` under Emscripten 4.0.15. The previously claimed
  Boost/Emscripten compile failure did not reproduce. The former manual
  simplex-tree expansion remains available through explicitly named `*Manual`
  methods and is differential-tested against the GUDHI-native path.

### Performance
- Weighted alpha complex construction is **2.9x faster natively / 1.8x faster
  end to end through WASM**. Profiling put 95% of `weighted_alpha_complex_3d`
  in the filtration sweep rather than in the geometry (n=500: 21.98 ms of
  23.48 ms, against 1.12 ms for the Geogram triangulation). The sweep kept
  every simplex in a `std::map<std::vector<int>, double>` with a second
  `std::map` for the sphere cache, allocating a vector key per facet lookup and
  walking a red-black tree of heap-allocated vectors. Simplices are now sorted
  vertex tuples padded to four slots with `-1`, held in one sorted contiguous
  array per dimension, with facets resolved once into a precomputed table that
  both sweeps index directly.

  Output is unchanged rather than merely equivalent: every vertex index is
  `>= 0 > -1`, so lexicographic order on the padded tuple is exactly
  `std::vector<int>`'s, and both the per-dimension sweep order and the final
  emission order match the previous `std::map` layout element for element.
  Visit order is load-bearing — in the descending sweep the first coface to
  reach an unassigned non-Gabriel facet assigns it while later cofaces take a
  min. Verified by a differential harness feeding both sweeps the identical
  triangulation: 312 cases (generic, integer-grid, coplanar, collinear,
  coincident, duplicate-heavy, and 200–800 point clouds, weighted and
  unweighted) bit-identical in simplices, order and filtration values, clean
  under ASan/UBSan. Measured on an Apple M2 Ultra, median of 5:

  | | Before | After | |
  |---|---:|---:|---:|
  | native, n=500 | 23.478 ms | 8.228 ms | 2.85x |
  | native, n=2000 | 111.263 ms | 37.861 ms | 2.94x |
  | wasm, n=500 (end to end) | 40.60 ms | 22.85 ms | 1.78x |

### Fixed
- `onRuntimeInitialized` is no longer invoked a second time manually after
  Emscripten has already called it.
- Wasserstein exponents below 1 (including `NaN`) are rejected in the
  TypeScript wrapper before allocating WASM vectors; the C++ entry points keep
  the same validation for direct embind callers.

### Docs
- SPEC.md NFR-1 now requires MIT and forbids reintroducing a copyleft
  dependency; it previously mandated GPL-3.0-or-later and forbade MIT.
  README and WASM_HONESTY.md updated to describe `src/geom/` and
  Geogram instead of CGAL, and CGAL removed from the documented build
  prerequisites.
- Honesty pass: public package unpublished (no working registry install).
  Only GitHub Release v0.1.0 exists; asset is tda-wasm-dist.tar.gz
  (not v0.1.1 / tda-wasm-release.tar.gz). Rips remains labeled experimental.
  Wasserstein documented as Hera-backed OT with explicitly named greedy
  fallbacks. Removed all-GUDHI-algorithms claim.
  Quick Start uses stable weighted alpha, not unlabeled Rips.
  Zigzag JSON ground-truth fixture labeled insert-only (no deletions).
  Rips construction ratio labeled slower / marshalling-bound (not a speed boast).
- Provenance sweep: labels that still called weighted alpha, Čech, bottleneck
  or the witness complex "GUDHI native", or advertised a `CGAL Epick_d` kernel,
  now name the real implementation. Covers `src/persistent_cohomology.ts`,
  `src/persistent_cohomology_types.ts`, the `computeBottleneckDistance` comment
  in `src/persistent_cohomology.cpp`, `scripts/build_ph.sh`, `demos/`,
  `examples/`, `benchmarks/` and two test-file headers.
- THIRD_PARTY_LICENSES.md: added the Emscripten runtime libraries that ship
  inside the binary (musl libc MIT; libc++, libc++abi and compiler-rt
  Apache-2.0 WITH LLVM-exception); pinned GUDHI to 3.11.0 and reproduced its
  MIT text in full — note the upstream `LICENSE` copyright line is
  "Copyright (c) 2014-2019 The GUDHI developers.", with Inria's line appearing
  in the individual headers; and demoted Eigen to "include path only, NOT
  compiled in" (nothing includes it, verified by building the full release
  wasm with the Eigen path pointed at a nonexistent directory).
- README notes that the npm tarball ships `src/` for reference but cannot be
  compiled from it — building also needs the repo's `third_party/`.
- Precision and reproducibility disclosures added to README, SPEC.md and
  WASM_HONESTY.md. Triangulation combinatorics are exact (Geogram predicates);
  filtration *values* are double precision with tolerance-based degeneracy
  handling. Emission order among equal filtration values is not part of the
  API. Reproducibility is claimed only for input in general position: on
  exactly cospherical input (integer lattices) the simplex set itself differs
  between two calls in the same process — 40/40 integer-grid clouds differed
  against 0/40 for random double-precision clouds — because Geogram picks
  among several valid regular triangulations using an insertion order seeded
  from `std::random_device` plus a process-global RNG that advances between
  calls. Pre-existing behavior, unchanged by the sweep rewrite, and it does not
  affect the oracle fixtures, whose inputs are in general position.

### Benchmarks
- Whole suite re-measured 2026-08-28 on the CGAL-free build (same machine,
  Node and generator as the 2026-06-11 run). The one controlled comparison is
  weighted alpha at 500 points: 39.42 ms on the CGAL v0.1.0 build, 40.60 ms
  CGAL-free before the sweep rewrite (1.03x), 22.85 ms after (0.58x). Dropping
  CGAL cost about 3%, not the ~1.6x that had been assumed. Every other
  old-vs-new ratio conflates at least two changes — the June run also predates
  the release build flags (SIMD, `ASSERTIONS=0`, landed one day later) and the
  `persistence_dim_max` fix — and RESULTS.md now says so. The superseded June
  table is kept in a labelled appendix rather than deleted.
- RESULTS_COMPARISON.md regenerated with real cross-package numbers against
  Python GUDHI 3.12.0, ripser.py 0.6.15 and numpy 2.1.3, all run back to back
  on one machine. The June run had recorded "Native Python GUDHI comparison:
  not run — module not installed". Docker was unavailable, so this is a host
  run; `make_comparison_md.py` now reports the environment it saw instead of
  asserting "container".
- Toolchain lines are derived rather than hand-maintained, which is how the
  stale "CGAL 6.1" line survived: `scripts/build_ph.sh` writes
  `dist/build_info.json` (emsdk version, build mode, C++ standard, GUDHI
  include dir, geometry backend) and `benchmark_wasm.mjs` copies it into the
  result JSON.
- The Wasserstein benchmark section was still labelled "greedy approximation"
  while calling the Hera-backed default, which is why it reports 108 ms at 500
  pairs where the June table shows 0.39 ms. Different algorithms, not a
  regression.

### Tests
- Added differential tests between GUDHI-native and manual Rips construction,
  including dimension-zero and validation paths.
- Added an LLVM-instrumented Emscripten coverage build. The WASM module exports
  its raw profile bytes only in `BUILD_MODE=coverage`; `llvm-profdata` and
  `llvm-cov` report `src/persistent_cohomology.cpp` without treating wrapper
  coverage as C++ coverage.
- Added c8 source-map coverage for `src/*.ts`, including wrapper validation,
  initialization, backend-error wrapping, and cleanup paths.
- Added Hera-vs-greedy Wasserstein differential tests on identical inputs.
- Zigzag insert-only sequences labeled insert-only (not true zigzag).
- Alpha golden is weighted 3D (points + weights), not unweighted 4D.
- `test/native/`: zero-dependency C++ TDD harness for the geometry module
  (`run.sh`; ASan/UBSan; oracle fixtures generated from the prior release's
  binary via `gen_*_fixture.mjs`). 78 tests, including 12 for the witness
  complex against 20 recorded oracle cases (457 simplices).

### CI
- CI runs Node **20** only (not an 18/20 matrix; no dist-sync step).
  `package.json` engines remains `>=18`; SIMD/runtime floor is Node 16.4+.
  C++ headers in CI are GUDHI **3.11.0**; Python `ground_truth.json` for
  rips/bottleneck/zigzag was generated with GUDHI **3.12.0** — not the same.
- CI no longer downloads or stages CGAL headers, and runs `test/native/run.sh`
  before the WASM build.
- Fixed the build break that made run 32740401696 the first red run on this
  work. Removing CGAL took Boost off the CGAL include path, and the
  replacement auto-detection loop in `scripts/build_ph.sh` ended at
  `/usr/include` — where ubuntu's libboost-dev installs. `-I/usr/include`
  reached `em++`, the host glibc headers shadowed the Emscripten sysroot, and
  the build died in `stdint.h` on a missing `bits/libc-header-start.h`.
  `build_ph.sh` now stages GUDHI or Boost out of `/usr/include` before
  compiling (so a plain `npm run build:wasm` works on a stock Linux box, which
  it previously did not), and CI pins `BOOST_INCLUDE_DIR` to the staged
  `headers/` directory.
- Dropped `libeigen3-dev` and `EIGEN_INCLUDE_DIR` from CI: nothing includes
  Eigen and none of it reaches the `.wasm`.
- `test/native/run.sh` gained `test/native/lsan.supp`. The first ubuntu run of
  the native step failed with every assertion passing: LeakSanitizer, which is
  enabled with ASan on Linux but absent on macOS, aborted the Geogram-linking
  binaries over the 112-byte `GEO::Logger` singleton that `GEO::initialize()`
  allocates and only `GEO::terminate()` frees. `src/geom` initializes Geogram
  lazily and never terminates it — the library has no shutdown entry point.
  Suppressed rather than disabling leak detection, and scoped to the Logger
  constructor so `src/geom`'s own allocations stay checked.
- Bumped `actions/checkout`, `actions/setup-node`, `actions/upload-artifact`
  to v7 and `mymindstorm/setup-emsdk` to v16, off the deprecated Node 20
  action runtime.

## [0.1.0] - 2026-07-07

### 2026-06-12

#### Fixed
- **Essential classes in the complex's top dimension were dropped** (#2).
  All simplex-tree persistence computations (`computePersistence`,
  `computeBettiNumbers`, `computePersistentBettiNumbers`,
  `getPersistentPairs`, `computeBettiCurve`) now construct GUDHI's
  `Persistent_cohomology` with `persistence_dim_max=true`. Previously a
  3-cycle reported no H1 and an octahedron Rips complex no H2.
- **`computeBettiNumbers` returned wrong values below max filtration** (#3).
  Same root cause: the truncated simplex tree's top dimension was skipped
  entirely (a vertices-only tree reported `[0]` instead of `[3]`).
- Regenerated `test/ground_truth.json` with `persistence_dim_max=True`
  (GUDHI Python 3.12.0; CI C++ headers are GUDHI 3.11.0) — the old reference data had the same bug baked in
  (e.g. the unit square at threshold 1.0 was missing its essential H1 pair,
  and threshold 0.5 had no H0 pairs at all).

#### Added
- Regression tests for #2/#3 (`test/dim_max_regression.test.mjs`).
- **Containerized comparative benchmark suite** (`benchmarks/Dockerfile.bench`):
  tda-wasm vs native Python GUDHI vs ripser.py, all in one container on
  bit-identical datasets (shared LCG) with identical methodology. Report in
  `benchmarks/RESULTS_COMPARISON.md`; README Performance section now states
  honest cross-package ratios instead of wasm-only numbers.

#### Changed (build)
- **Release builds are now properly optimized**: `ASSERTIONS=0`, no
  `STACK_OVERFLOW_CHECK`, native WASM exceptions (`-fwasm-exceptions`
  replacing the JS-emulated catching path), and WASM SIMD (`-msimd128`).
  1.25–1.8x faster across all benchmarked operations; binary 1.0 MB → 788 KB.
  Debug builds keep assertions and stack checks. Browser floor rises to
  WASM-SIMD support: Chrome 91+, Firefox 89+, Safari 16.4+, Node 16.4+.

#### Fixed (wrapper)
- Stack overflow in `computePersistence` result assembly on diagrams with
  ~100k+ pairs (`Math.max(...spread)` replaced with a linear reduce). Hit in
  practice now that the #2 fix surfaces large essential-H2 families on
  complete 2-skeletons.

### 2026-06-11

#### Changed (Important)
- **License corrected from MIT to GPL-3.0-or-later.** The distributed WASM
  binary statically links CGAL's dD Triangulations package (GPL-3.0-or-later),
  used by the alpha complex, so the binary is a GPL derivative work and cannot
  be released under MIT. Added THIRD_PARTY_LICENSES.md with full attribution
  (GUDHI MIT, CGAL GPL/LGPL, Boost BSL-1.0, Eigen MPL-2.0, Emscripten MIT).
- Moved `typescript` from runtime dependencies to devDependencies.

#### Fixed
- **Memory leaks in the TypeScript wrapper.** All compute functions now release
  Emscripten vectors via try/finally on both success and error paths; loop
  temporaries (`SimplexData`, `VectorInt` handles) are explicitly deleted.
- `initialize()` now validates that all required WASM exports are present and
  throws a clear error listing missing exports instead of failing on first call.

#### Added
- Heap-growth regression test (`test/memory.test.mjs`).
- CI workflow (typecheck, build, tests on Node 20). Not a Node 18/20 matrix; no dist-sync step in the current workflow.

### 2025-11-15

#### Added
- **[demos/alpha_complex_visualization.html]** New interactive Plotly visualization demo
  - Computes alpha complex for circle and sphere samples using WebAssembly
  - Interactive 3D visualization with Plotly showing points and edges
  - Adjustable parameters: geometry type (circle/sphere/both), number of points, radius, weights
  - Real-time statistics showing simplex counts by dimension (0-3 simplices)
  - Responsive gradient UI with detailed result analysis
  - Demonstrates WASM computation on meaningful geometric samples
  - Note in demo clarifies that persistent homology is NOT included in WASM module

### 2025-11-12

#### Removed (Breaking Changes)
- **[demos/wasm_comparison_demo.html → demos/wasm_demo.html]** Removed mock Python comparison
  - Eliminated fake Python results that were simulating computation with hardcoded data
  - Removed misleading "Python vs WebAssembly" comparison UI
  - Converted to pure WebAssembly demo showcasing real computation
  - The demo now only shows actual WASM results, not fake comparisons
  - This was misleading users into thinking they were seeing real performance comparisons

- **[package.json]** Removed placeholder lint and format scripts
  - Removed `"lint": "echo 'Linting not configured yet...'"` placeholder
  - Removed `"format": "echo 'Formatting not configured yet...'"` placeholder
  - These scripts provided no value and cluttered the scripts section
  - If linting/formatting is needed in the future, proper tools should be configured

#### Changed
- **[demos/wasm_demo.html]** Completely redesigned demo to focus on WebAssembly capabilities
  - Updated title from "Python vs WebAssembly" to "WebAssembly Demo"
  - Simplified layout to single-column design
  - Updated chart to show simplex distribution instead of fake comparison
  - Improved styling for better chart readability with dark theme
  - Updated "About" section to accurately describe what the demo does

#### Rationale
The mock Python comparison was fundamentally dishonest - it pretended to show performance
comparisons between Python and WebAssembly, but the "Python" side was just hardcoded fake
data with a setTimeout delay. This could mislead users about actual performance characteristics.
The demo now honestly showcases WebAssembly computation without false comparisons.

### 2025-10-12

#### Added
- Created LICENSE file (MIT License)
- Added comprehensive .gitignore with proper patterns for:
  - Node.js dependencies
  - Build artifacts
  - TypeScript outputs
  - Editor configurations
  - OS-specific files
  - Environment variables
  - Testing and temporary files
- Added new npm scripts:
  - `build:ts` - Build TypeScript only
  - `clean` - Clean build artifacts and dependencies
  - `lint` - Placeholder for future ESLint integration
  - `format` - Placeholder for future Prettier integration

#### Fixed
- **[src/index.ts:8]** Corrected import path from `../../dist/alpha_wasm.mjs` to `../dist/alpha_wasm.mjs`
  - The previous path was incorrect and would fail module resolution
  - The correct relative path from src/ to dist/ is one level up, not two

- **[src/types.ts:37-39]** Added type declarations for WebAssembly module export
  - Added `createModule` function declaration
  - Added default export for better type inference
  - This provides proper TypeScript typing for the generated WASM module

- **[demos/python_alpha_demo.py:74]** Fixed Python f-string formatting errors:
  - Line 74: `{filtration".4f"}` → `{filtration:.4f}`
  - Line 129: `{point[0]".1f"}` → `{point[0]:.1f}` (and similar for other coordinates)
  - Line 148: `{i+1"2d"}. {dim"1d"}` → `{i+1:2d}. {dim:1d}`
  - These syntax errors would have caused runtime failures

- **[demos/ts_wrapper_demo.ts:1]** Removed invalid shebang `#!/usr/bin/env ts-node`
  - ts-node is not a standard shell interpreter
  - The script should be run via `npm run demo:ts` instead
  - Added clarifying comment about proper usage

- **[package.json:10-20]** Improved npm scripts:
  - Fixed `build:wasm` to include `chmod +x` for build.sh
  - Simplified `demo:wasm` command (removed echo that would never execute)
  - Added missing convenience scripts for development workflow

- **[.gitignore]** Completely rewrote .gitignore for comprehensive coverage:
  - Was missing many important patterns
  - Now properly ignores TypeScript build outputs
  - Includes editor and OS-specific files
  - Follows modern Node.js project best practices

#### Repository Structure Issues Identified

The following issues were identified but not automatically fixed:

1. **Not a Git Repository**: The directory is not initialized as a git repository despite having a .gitignore file
   - Fix: Run `git init` to initialize the repository

2. **Missing node_modules**: Dependencies are not installed in the root project
   - Fix: Run `npm install` to install TypeScript and related dependencies

3. **TypeScript Compiler Not Available**: Cannot run type checking without dependencies
   - Fix: Run `npm install` first, then `npm run typecheck`

4. **Multiple Sub-projects**: The repository contains multiple independent projects:
   - Root project (TypeScript wrapper for WASM)
   - `alpha-complex-demo/` (React/Vite demo with its own package.json)
   - May benefit from monorepo structure or clearer separation

5. **Missing Build Verification**: Unable to verify if WASM build works without Emscripten SDK
   - Requires: Emscripten SDK, GUDHI headers, CGAL headers
   - Fix: Follow build instructions in README.md

#### Recommendations for Future Improvements

1. **Add ESLint Configuration**: For consistent TypeScript/JavaScript code style
2. **Add Prettier Configuration**: For automatic code formatting
3. **Add Testing Framework**: Jest or Vitest for unit tests
4. **Add CI/CD Pipeline**: GitHub Actions for automated testing and building
5. **Consider Monorepo Structure**: Use tools like pnpm workspaces or Turborepo
6. **Add Contributing Guidelines**: CONTRIBUTING.md with development workflow
7. **Add Issue Templates**: For bug reports and feature requests
8. **Improve Documentation**: Add API documentation with TypeDoc
9. **Add Example Projects**: More comprehensive usage examples
10. **Version Management**: Consider semantic-release for automated versioning

#### Summary of Changes

**Total Files Modified**: 6
- src/index.ts
- src/types.ts
- demos/python_alpha_demo.py
- demos/ts_wrapper_demo.ts
- package.json
- .gitignore

**Total Files Created**: 2
- LICENSE
- CHANGELOG.md

**Critical Issues Fixed**: 7
- Import path error (would break TypeScript compilation)
- Python syntax errors (would cause runtime crashes)
- Missing LICENSE file (required for open source)
- Incomplete .gitignore (would commit unnecessary files)
- Invalid shebang (would confuse users)
- Missing type declarations (would cause type errors)
- Incomplete package.json scripts (reduced developer efficiency)
