# Changelog

Every user-visible change to `@topolab/tda`, the npm package, is listed here,
and to the Python package `topolab-tda` and the Rust crate `topolab-tda`, each
under its own name. The format follows
[Keep a Changelog](https://keepachangelog.com/en/1.1.0/); each package's
versions follow [Semantic Versioning](https://semver.org/).

## [Unreleased]

### Added

- Rust provides `alpha_complex` and `AlphaRows` for the simplices of an alpha
  complex without its tables of faces.
- Rust provides `Bulk::into_persistence`, which reduces a complex in its own
  arrays when it is not needed afterwards.

### Changed

- `alphaPersistence` in TypeScript and `alpha_persistence` in Rust and Python
  read the diagram of points in space off their triangulation, without building
  and sorting the alpha complex. The pairs, their order and every bit of the
  endpoints are the same, except where a wrong radius was corrected (see Fixed).
  All of H0 to H2 over F2 for 32,000 points of the Stanford Dragon takes 102 ms
  with `@topolab/tda` (WebAssembly, Node 24) instead of 274 ms, and 79 ms with
  the crate `topolab-tda` (Rust) instead of 226 ms; for 100,000 points on a
  torus, 307 ms instead of 924 ms and 248 ms instead of 798 ms. (Apple M2 Ultra,
  one thread, medians of at least 7 calls, means of three rounds, 2026-12-31.)
  After the first of these calls the WebAssembly memory is 38.6 MiB instead of
  44.4 MiB.
- `alphaPersistence` with `complex: true` and `alphaComplex` (Rust:
  `alpha_diagram_and_complex` and `alpha_complex`) read the simplices of points
  in space off the triangulation in the same way. The rows, their order and
  every bit of the values are the same, with the same exception. With
  `@topolab/tda`, the 32,000 points take 167 ms and 157 ms instead of 282 ms and
  234 ms (as above), in 38.6 MiB of memory instead of 44.4 MiB and 65.8 MiB.
- Alpha persistence of points in a plane is a little faster and needs less
  memory. With the crate `topolab-tda`, 100,000 uniformly random points take
  126 ms instead of 133 ms, and as many on a square lattice 93 ms instead of
  202 ms (as above). With `@topolab/tda`, the first call for the random points
  leaves 30.9 MiB of WebAssembly memory instead of 41.9 MiB.
- `cechPersistence` of points in one to three dimensions reduces the
  Delaunay–Čech complex in its own arrays, and the balls of its triangles are
  found faster, for `delaunayCechComplex` too. With `@topolab/tda`, 2,000 points
  of the Stanford Dragon take 11 ms instead of 15 ms (as above), in 5.7 MiB of
  memory instead of 7.1 MiB.
- Complexes given by their simplices, zigzags, and grids with one axis or more
  than three need less memory for their diagrams, because the reduction keeps
  the pairs it has found in a quarter of the space.
- Points with many ties, such as a lattice, a sphere or rings, and points whose
  coordinates differ by many powers of ten are triangulated faster, in every
  function that needs their Delaunay triangulation: signs that floating-point
  numbers leave open are now found in integers. With the crate `topolab-tda`,
  the alpha diagram takes 19 ms instead of 51 ms for a cubic lattice of 4,096
  points, 4.7 ms instead of 19 ms for 1,000 points on a sphere, and 20 ms
  instead of 180 ms for 5,300 points whose coordinates are spread over all
  powers of ten from 10^-30 to 1 (as above).
- Weighted points in space that others hide need no room for tetrahedra of their
  own. `alphaPersistence` in `@topolab/tda` has a diagram for 16,777,216 points
  most of which are hidden; it refused them before.
- Rust: `regular_triangulation_3d` returns the same tetrahedra in another order.
  The order was never documented; it depends only on the input and is the same
  in Rust and WebAssembly. An order-k Delaunay mosaic that is refused because
  five points lie on a common sphere may name another of those points in its
  message.

### Fixed

- The radius of an extremely thin simplex could be wrong, at worst in its first
  digit: the squared radii of triangles and tetrahedra in space, and the radii in
  Čech and Delaunay–Čech complexes in two to four dimensions, where the area or
  the volume is less than about 10^-155 of that of a regular simplex of the same
  size, for example because two vertices are that close to each other. They are
  within the documented 2^-44 of the exact value now, as all others are.
- Rust: the sign of `power_side` could be wrong where a squared distance and a
  weight add up to more than the largest double but the power distance does not.
  It is exact there now, as everywhere else.
- Rust: the bounds that `geometry::circumball::Ball` states for the radius of an
  edge and for squared radii were up to a few units in the last place too small.
  No containment test was wrong. Čech and Delaunay–Čech values can change by one
  or two units in the last place where a simplex is so thin that these bounds
  cannot tell its radius from that of its longest edge: they decide which of the
  two it gets.

## [0.6.0] — npm package `@topolab/tda`

## [0.4.0] — Python package and Rust crate `topolab-tda`

### Breaking changes and migration

Replace the names below. There are no compatibility aliases. A dash means
the language did not expose that name.

| API | TypeScript | Rust | Python |
| --- | --- | --- | --- |
| Order-k Delaunay mosaic | `kFoldCoverComplex` → `orderKDelaunayMosaic` | `kfold_cover` → `order_k_delaunay_mosaic` in `kfold` | `k_fold_cover_complex` → `order_k_delaunay_mosaic` |
| Mosaic persistence | `kFoldCoverPersistence` → `orderKDelaunayMosaicPersistence` | `kfold_cover_persistence` → `order_k_delaunay_mosaic_persistence` | `k_fold_cover_persistence` → `order_k_delaunay_mosaic_persistence` |
| Mosaic result | `KFoldCoverComplex` → `OrderKDelaunayMosaic` | `KFoldCover` → `OrderKDelaunayMosaic` | `KFoldCoverComplex` → `OrderKDelaunayMosaic` |
| Options and diagnostics | `KFoldCoverComplexOptions` → `OrderKDelaunayMosaicOptions`, `KFoldCoverPersistenceOptions` → `OrderKDelaunayMosaicPersistenceOptions`, `KFoldCoverDiagnostics` → `OrderKDelaunayMosaicDiagnostics` | `Diagnostics` unchanged | `KFoldCoverDiagnostics` → `OrderKDelaunayMosaicDiagnostics` |
| Lower-level builders | Wasm `kFoldCoverComplexFlat` → `orderKDelaunayMosaicFlat`, `kFoldCoverPipeline` → `orderKDelaunayMosaicPipeline` | `kfold_cover_complex_3d` → `order_k_delaunay_mosaic_3d`, also with `_with_cap`, `_with_ties` and `_brute_force` | — |
| Nested layers | `nestedAlphaComplex(p, { colors, layerCount: n })` → `chromaticAlphaComplex(p, { colors, layers: n })` | `nested_alpha_complex` → `chromatic_alpha_layers` in `chromatic_alpha`, `layer_count` → `layers` | `nested_alpha_complex(p, colors=c, layer_count=n)` → `chromatic_alpha_complex(p, colors=c, layers=n)` |
| Layer types | `NestedAlphaComplexOptions` → `ChromaticAlphaLayersOptions`, result `ChromaticAlphaLayers` | `NestedAlpha` → `ChromaticAlphaLayers` | `NestedAlpha` → `ChromaticAlphaLayers` |
| Vine terminology | `knots` → `breakpoints` | `knots` → `breakpoints` | `knots` → `breakpoints` |
| Rhomboid diagnostic | `intervalAnomalies` → `incompleteRhomboidIntervals`, Wasm `numIntervalAnomalies` → `numIncompleteRhomboidIntervals` | `interval_anomalies` → `incomplete_rhomboid_intervals` | `interval_anomalies` → `incomplete_rhomboid_intervals` |
| Bricks | — | `find_universal_brick` → `find_brick_over_every_field`, `is_universal_brick` → `is_brick_over_every_field` | — |
| Witness cutoff and scale | `maxSquaredRelaxation` → `maxAlphaSquare`, `squaredRelaxation` → `alphaSquare` | `max_alpha_square` unchanged | `max_squared_relaxation` → `max_alpha_square`, `squared_relaxation` → `alpha_square` |
| Thinning model | `ripsThinningLadder` → `ripsThinningModel`, `RipsThinningOptions` → `RipsThinningModelOptions` | `rips_thinning_ladder` → `rips_thinning_model` | `rips_thinning_ladder` → `rips_thinning_model` |
| Coupled alpha encoding | `survivors-and-complement` → `subset-x-and-complement`, `survivors-and-all-points` → `subset-x-and-all-points` | `coupled_alpha_survivors_and_all_points` → `coupled_alpha_subset_x_and_all_points` | `survivors-and-complement` → `subset-x-and-complement`, `survivors-and-all-points` → `subset-x-and-all-points` |
| Box option, result and scale | `growth` → `weight`, `growthRadius` → `stepLength` | `alpha` and `step_size` unchanged | `growth` → `weight`, `growth_radius` → `step_length` |
| Connected persistence diagram | `couplings` → `lineSegments`, `CpdCouplingV1` → `CpdLineSegmentV2` | `couplings` → `line_segments`, `Coupling` → `LineSegment` | `couplings` → `line_segments` |
| Record format | `topolab.cpd.v1` → `topolab.cpd.v2`, `CpdRecordV1` → `CpdRecordV2`, `CpdPointV1` → `CpdPointV2` | — | `topolab.cpd.v1` → `topolab.cpd.v2` |
| Barcode on a slice | `fiberedBarcode` → `barcode`, `FiberedBarcode` → `Barcode` | `Presentation::slice` unchanged, `Arrangement::barcode` unchanged, `Arrangement::barcodes` unchanged | `fibered_barcode` → `barcode`, `FiberedBarcode` → `Barcode` |
| Persistence image | Pixel-centre samples → Gaussian mass integrated over each pixel, weighted by persistence to `weightPower` | Same, with `weight_power` | Same, with `weight_power` |
| Rips-type ellipsoid cutoff (inclusive, still 2r) | `maxEdgeLength` → `maxFiltration` | `max_filtration` unchanged | `max_edge_length` → `max_filtration` |
| Simplex cap in capacity errors | `parameters.maxDim` → `parameters.maxSimplexDim` for simplex limits | — | — |
| Mosaic diagnostic before filtering | `clampedCells` → `cellsWithNonfiniteSquaredRadius` | `clamped_cells` → `cells_with_nonfinite_squared_radius` | `clamped_cells` → `cells_with_nonfinite_squared_radius` |
| Mosaic radius reference | `squaredRadiusBound` → `squaredRadiusReference` | `squared_radius_bound` → `squared_radius_reference` | `squared_radius_bound` → `squared_radius_reference` |
| Flag builders, function-Rips builders, ladder field and truncation (simplex limits only) | — | `max_dim` → `max_simplex_dim` | — |
| Capacity error caller | `longPairs` → public caller, `ripsRepresentatives` and `ripsRepresentativesFromDistanceMatrix` → `ripsPersistence` | — | — |
| Wasserstein cost-entry limit | `diagramWasserstein` and `diagramBottleneck` | `distances::wasserstein` and `distances::bottleneck` | `diagram_wasserstein` and `diagram_bottleneck` |
| Farthest-point count only | `landmarks` → `numLandmarks` | `num_landmarks` unchanged | `landmarks` → `num_landmarks` |
| Ellipsoidal Čech simplex values and cutoff | — | `ellipsoid::cech::simplices` returns `CechSimplices.values` in r and takes `fit.max_filtration` in r, previously 2r. Halve old values and cutoffs. | — |
| Rips-type ellipsoid scale including optional complex | `edgeLength` → `twiceRadius` | — | `edge_length` → `twice_radius` |
| Optional projection | `flatTolerance` → `relativeProjectionTolerance`, `flattened` → `projectionInfo`, `Flattened` → `ProjectionInfo`, `FlattenableComplex` → `ComplexWithOptionalProjection` | `flat_tolerance` → `relative_projection_tolerance`, `flattened` → `projection_info`, `Flattened` → `ProjectionInfo` | `flat_tolerance` → `relative_projection_tolerance`, `flattened` → `projection_info`, `Flattened` → `ProjectionInfo`, `FlattenableComplex` → `ComplexWithOptionalProjection` |
| Ellipsoidal Čech | `ellipsoidCechComplex` → `ellipsoidalCechComplex`, `ellipsoidCechPersistence` → `ellipsoidalCechPersistence`, `EllipsoidCechComplexOptions` → `EllipsoidalCechComplexOptions`, `EllipsoidCechPersistenceOptions` → `EllipsoidalCechPersistenceOptions` | `ellipsoid::cech::complex` unchanged, `ellipsoid::cech::persistence` unchanged | `ellipsoid_cech_complex` → `ellipsoidal_cech_complex`, `ellipsoid_cech_persistence` → `ellipsoidal_cech_persistence` |
| Rips-type ellipsoid | `ellipsoidRipsComplex` → `ripsTypeEllipsoidComplex`, `ellipsoidRipsPersistence` → `ripsTypeEllipsoidPersistence`, `EllipsoidRipsComplexOptions` → `RipsTypeEllipsoidComplexOptions`, `EllipsoidRipsPersistenceOptions` → `RipsTypeEllipsoidPersistenceOptions` | `ellipsoid::rips_complex` unchanged, `ellipsoid::rips_persistence` unchanged | `ellipsoid_rips_complex` → `rips_type_ellipsoid_complex`, `ellipsoid_rips_persistence` → `rips_type_ellipsoid_persistence` |
| Circumball error bounds | — | `ec` → `center_error_bound`, `er` → `squared_radius_error_bound`, `erad` → `radius_error_bound` | — |
| Minimum persistence filter | — | `min_persistence::is_long` → `min_persistence::keeps_pair`, `min_persistence::long_pairs` → `min_persistence::filter_pairs`, `min_persistence::long_representatives` → `min_persistence::filter_representatives` | — |
| Pairwise minimal intersection radius | — | `ellipsoid::pair_birth` → `ellipsoid::pair_minimal_intersection_radius`, `PairBirth` → `PairMinimalIntersectionRadius` | — |
| Induced chromatic subcomplex | `colorSubcomplex` → `chromaticSubcomplexIndices` | `color_subcomplex` → `chromatic_subcomplex_indices` | `color_subcomplex` → `chromatic_subcomplex_indices` |
| Wasm mosaic counts | `numClampedCells` → `numCellsWithNonfiniteSquaredRadius` | `num_clamped_cells` → `num_cells_with_nonfinite_squared_radius` | — |
| Wasm projection | `flattenedRank` → `projectionInfoRank`, `flattenedMaxDistance` → `projectionInfoMaxDistance` | — | — |
| Wasm Čech entry points | `ellipsoidCechComplexFlat` → `ellipsoidalCechComplexFlat`, `ellipsoidCechPipeline` → `ellipsoidalCechPipeline` | `ellipsoid_cech_complex_flat` → `ellipsoidal_cech_complex_flat`, `ellipsoid_cech_pipeline` → `ellipsoidal_cech_pipeline` | — |
| Wasm Rips-type entry points | `ellipsoidRipsComplexFlat` → `ripsTypeEllipsoidComplexFlat`, `ellipsoidRipsPipeline` → `ripsTypeEllipsoidPipeline` | `ellipsoid_rips_complex_flat` → `rips_type_ellipsoid_complex_flat`, `ellipsoid_rips_pipeline` → `rips_type_ellipsoid_pipeline` | — |
| Binding pair filter | — | `api::long_pairs` → `api::filter_pairs` | Private `_native.long_pairs` → `_native.filter_pairs` |

- For nested layers, label each point by its first layer. Row j of the
  shared chromatic alpha complex uses colours 0 through j. Omit `layers` in
  TypeScript or Python to get the complex alone.
- Vine breakpoints still use the parallel time, birth and death arrays
  indexed by offsets. No separate array needs to be copied.
- A box value at step j remains j times `stepSize` (Python `step_size`).
  The weight is α and the step length is π.
- A line segment joins two diagram points and carries a signed multiplicity.
  Use the column for your language when reading a version 2 record.

### Documentation

Clarified squared-radius scales, full-complex defaults, colour and layer
validation, the two Rust alpha reduction paths and the ellipsoid axes in §2.1.

## [0.5.0] — npm package `@topolab/tda`

### Breaking changes

- Coupled alpha now triangulates exact ties. Four sites of one colour on a square produce 11 simplices instead of the 15 in the closed nerve. A duplicate site of the same colour is joined to its first representative by an edge at squared radius zero.
- Raw Wasm callers must pass `minPersistence` as the sixth argument to `weightedAlphaPipeline`, using zero for the default filter. The TypeScript wrapper supplies this threshold. Read alternating birth and death values for dimension `d` from `groupedPairs[d]`. Empty dimensions have zero-length arrays. The flat `pairs` triples and the `empty` flag have been removed.
- Replace the raw `coupledAlphaComplex2DFlat` export with `chromaticAlphaComplexFlat`. Pass coordinates, dimension, colours, squared-radius cutoff, maximum simplex dimension and a boolean selecting survivors and all points.
- Alpha, weighted alpha and coupled alpha report a range error if a nonzero squared radius would round to zero or overflow. Exact zeros and representable subnormal values still work. When rescaling points, multiply weights and squared-radius cutoffs by the square of the scale factor.
- Čech, Delaunay–Čech and ellipsoid builders rescale intermediate calculations when needed. They report a range error if the requested radius or edge length itself is outside the representable range.

### Added

- `chromaticAlphaComplex` builds 2D and 3D complexes filtered by squared radius. `colorSubcomplex` and `nestedAlphaComplex` provide the simplex indices for inclusions in a shared filtration.
- `coupledAlphaComplex` now accepts spatial data and no longer has a 24-point limit. It uses survivors and their complement by default. Set `encoding` to `"survivors-and-all-points"` to use survivors and the full input.

### Fixed

- Coupled alpha includes edges exactly at the cutoff.
- When a third ellipsoid contains the contact point of two others, ellipsoidal Čech gives their edge and the triangle the same radius. This removes spurious positive H₁ intervals.
- Both WebAssembly loaders release the input source after loading and allow recovery after a trap.

### Changed

- Alpha persistence reuses facet storage during reduction and copies the optional simplex rows in batches to reduce peak memory.
- For H₀ alone without a cutoff, Rips persistence computes a minimum spanning tree directly from the points or distance matrix. Working memory grows linearly with the number of points.
- Sparse function-Rips presentations in degrees zero and one store ranks only for retained edges. Betti curves on ordered grids avoid creating sorted copies of births and deaths. Landscapes through level 16 skip intervals that cannot change the requested levels.
- For at least 1,024 points and up to 32 neighbours, ellipsoid geometry uses a k-d tree and writes drawing coordinates as each fit completes.

## [0.3.0] — Python package `topolab-tda` and Rust crate `topolab-tda`

### Breaking changes

- Coupled alpha now triangulates exact ties. Four sites of one colour on a square produce 11 simplices instead of 15. A duplicate site of the same colour is joined to its first representative by an edge at squared radius zero.
- In Rust, replace `coupled_alpha::coupled_alpha_complex_2d` with `chromatic_alpha::coupled_alpha_complex`. Pass the dimension, `u32` colours and an optional maximum simplex dimension. The new function returns `Result<FlatSimplices, Error>`. Also handle the new `Result<(), Error>` returned by `alpha::faces::faces_from_cells` for the 32-bit index limit.

### Added

- Python and Rust provide `chromatic_alpha_complex`, `color_subcomplex` and `nested_alpha_complex` for complexes and inclusions in 2D and 3D. Coupled alpha now accepts spatial inputs and more than 24 points. To use survivors and the full input, pass `encoding="survivors-and-all-points"` in Python or call `coupled_alpha_survivors_and_all_points` in Rust.
- Rust provides `alpha_boundary_flat` and `AlphaBoundary` for diagram-only reduction. Use `alpha_diagram_and_complex` and `AlphaDiagramAndComplex` to read the simplex rows alongside the diagram.

### Changed

- Alpha persistence reuses facet storage to reduce peak memory. Python transfers chromatic vertices, offsets and squared radii directly into NumPy arrays.

## [0.2.0] — Python package `topolab-tda` and Rust crate `topolab-tda`

### Breaking changes

- Alpha, weighted alpha and coupled alpha report a range error if a nonzero squared radius would round to zero or overflow. Exact zeros and representable subnormal values still work. When rescaling points, multiply weights and squared-radius cutoffs by the square of the scale factor.
- Čech, Delaunay–Čech and ellipsoid builders rescale intermediate calculations when needed. They report a range error if the requested radius or edge length itself is outside the representable range.
- In Rust, `alpha::weighted::filtration_from_cells` and `ellipsoid::pair_birth` now return `Result`. Handle the error or propagate it with `?`.

### Fixed

- Coupled alpha includes edges exactly at the cutoff.
- When a third ellipsoid contains the contact point of two others, ellipsoidal Čech gives their edge and the triangle the same radius. This removes spurious positive H₁ intervals.
- In Rust, the minimum enclosing ball routine bounds recursion depth by dimension. Large point clouds no longer exhaust the stack.
- In Rust, vineyard decomposition cancels repeated vertex incidences in pairs over the binary field when a custom view supplies more than two entries for an edge.
- The Python package checks for pending interrupts before locking a handle, so an already pending interrupt leaves the handle intact.

### Changed

- For H₀ alone without a cutoff, Rips persistence computes a minimum spanning tree directly from the points or distance matrix. Working memory grows linearly with the number of points.
- Sparse function-Rips presentations in degrees zero and one store ranks only for retained edges. Betti curves on ordered grids avoid creating sorted copies of births and deaths. Landscapes through level 16 skip intervals that cannot change the requested levels.
- For at least 1,024 points and up to 32 neighbours, ellipsoid geometry uses a k-d tree and writes drawing coordinates as each fit completes.

## [0.4.2] — npm package `@topolab/tda`

### Fixed

- Large alpha persistence computations over Z/2 reduce long, expensive
  boundary columns with bitsets. On the 32,000-point Stanford Dragon
  (H₀–H₂), the WebAssembly call in Chrome took 299 ms instead of 1,242 ms
  on an Apple M2 Ultra, with byte-identical intervals.
  ([#189](https://github.com/topo-lab/tda/pull/189))

### Changed

- The documentation site is built from a separate repository. Four retired
  demos were removed from the library repository, and the documentation
  continues at <https://topolab.ai/tda/docs/>.
  ([#188](https://github.com/topo-lab/tda/pull/188))

## [0.1.2] — Python package `topolab-tda` and Rust crate `topolab-tda`

### Fixed

- The Rust engine shared by the crate and the Python package uses bitsets
  to reduce long, expensive Z/2 boundary columns. On the same 32,000-point
  Stanford Dragon (H₀–H₂), the native Rust call took 257 ms instead of
  1,128 ms on an Apple M2 Ultra, with byte-identical intervals.
  ([#189](https://github.com/topo-lab/tda/pull/189))

### Changed

- The Rust API documentation links `Presentation::betti` to its method.
  ([#187](https://github.com/topo-lab/tda/pull/187))
- The documentation site now builds from a separate repository.
  ([#188](https://github.com/topo-lab/tda/pull/188))

## [0.4.1]

### Fixed

- **`--xbins` and `--ybins` written in a RIVET input file** were ignored by
  `rivetPresentation` (Python `rivet_presentation`, Rust
  `two_parameter::rivet_presentation`). The module is now coarsened as RIVET
  1.1.0 coarsens it, as measured with its console: on an axis with `b` bins
  the grid is `lo + k (hi − lo) / b`, `k = 1 … b`, from the least to the
  greatest grade of the bifiltration on that axis (every cell's: the
  function values or minus the degrees, 0 and the edges up to `--maxdist`;
  every grade of a bifiltration file; the generators of a FIRep), every
  grade rounded up; an axis whose bifiltration has at most `b` distinct
  grades is left as it is. RIVET's sample files `test-points2.txt` and
  `test-points2_1.txt` now give RIVET's Betti numbers.
- **`--homology` written in a RIVET input file** was ignored. Without
  `degree` the degree is now the file's `--homology`, else 0, and a
  `degree` given overrides it, as RIVET's `-H` does; the result's `degree`
  is the degree used. Python's `degree` defaults to `None`; the Rust
  `rivet_presentation` takes it as `Option<u32>`, and `RivetInput::homology`
  and `RivetInput::bins` give the flags. A `--homology` that is not an
  integer from 0 to 254, or an `--xbins` or `--ybins` that is not a
  non-negative integer, is refused with its line (a `TypeError` when it is
  not a number, else a `RangeError`, Python `ValueError`), as RIVET refuses
  the file.
- **An empty bifiltration** (a `bifiltration` file with no simplices, as
  RIVET's `bifiltration_empty.txt`) was refused (`bifiltration must list at
  least one simplex`). It is the zero module, as in RIVET, and
  `parseRivetInput` reads it as a bifiltration with no cells.
- **`coarsenPresentation`** (Python `coarsen_presentation`, Rust
  `Presentation::coarsen_bins`) rounded a grade equal to a grid value in
  decimal, but not in binary, up to the next grid value: 0.1 on the grid of
  3 bins over `[0, 0.3]`, whose first value as a double is below 0.1.
  Grades are now compared with the grid exactly, each number as the
  shortest decimal that reads as it, as RIVET compares exact rationals.

## [0.1.1] — Python package `topolab-tda` and Rust crate `topolab-tda`

### Changed

- **The packages name their source repository.** The PyPI page of
  `topolab-tda` lists Repository, Issues and Changelog, and the crates.io
  pages of `topolab-tda` and of its two support crates,
  `topolab-memory-phase` and `topolab-musl-math` (both 0.1.1 too), link the
  repository, <https://github.com/topo-lab/tda>, which is public. No function
  and no result changes: the code is that of 0.1.0.

## [0.1.0] — Python package `topolab-tda`, first release

### Added

- **The Python package** `topolab-tda`, imported as `topolab_tda`: every
  function of `@topolab/tda` 0.4.0 but `load`, `unload` and `isLoaded`, under
  its snake_case name, with the same options as keyword-only arguments and
  the same defaults; `topolab_tda.ladder` and `topolab_tda.experimental` as
  the entry points `@topolab/tda/ladder` and `@topolab/tda/experimental`.
  NumPy arrays in and out (a diagram's `pairs[k]` is an `(n, 2)` array), the
  results as frozen dataclasses, the refusals as `TypeError`, `ValueError`,
  `MemoryError` and `RuntimeError` with the npm package's messages. It calls
  the same Rust engine through PyO3, and every engine call releases the GIL.
  Wheels (abi3) for CPython 3.10 and later on macOS arm64 and x86-64, Linux
  x86-64 and aarch64 (manylinux_2_28) and Windows x86-64; the source
  distribution builds with Rust 1.85 or later. NumPy 1.23 or later is its
  only dependency.

## [0.1.0] — Rust crate `topolab-tda`, first release

### Added

- **The Rust crate** `topolab-tda`, the engine the npm and Python packages
  call, compiled natively: Vietoris–Rips persistence with representatives,
  cubical persistence of images and volumes, the alpha, Delaunay–Čech, Čech,
  witness, k-fold cover, ellipsoid, wing and box complexes, persistence of
  any filtered complex over Z/p, zigzag persistence, vineyards,
  volume-optimal cycles, Betti curves, persistence landscapes and images, and
  two-parameter persistence over Z/2 with RIVET's input files. Pure Rust
  (`#![forbid(unsafe_code)]`), Rust 1.85 or later; invalid input returns
  `Err(topolab_tda::Error)`. The diagram distances are in the crate
  `topolab-ot`.

## [0.4.0]

### Added

- **Two-parameter persistence** (experimental, over Z/2).
  `functionRipsPresentation`, `degreeRipsPresentation` and
  `bifiltrationPresentation` compute a minimal presentation of the homology
  of a function-Rips or degree-Rips bifiltration or of any bifiltered
  complex, one grade a cell or several; `bigradedBetti` gives the bigraded Betti numbers and
  the Hilbert function, and `fiberedBarcode` the barcode along one or
  several lines. The live example of the Two-parameter persistence guide
  shows them.
  `coarsenPresentation` coarsens a presentation onto RIVET's grid of bins,
  and `augmentedArrangement` (`@topolab/tda/experimental`, a handle that owns
  native memory) builds RIVET's augmented arrangement, whose
  `fiberedBarcode` answers from a stored barcode template per cell; its
  barcodes agree with RIVET's in `benchmarks/two_parameter/rivet_fibered.py`.
  `parseRivetInput` reads RIVET's input data files, `rivetPresentation`
  computes the module such a file describes, and `firepPresentation` the
  module of a chain complex of free bigraded modules (RIVET's FIRep).
  `rivetPresentation` computes RIVET's built-in functions
  (`--function balldensity[r]`, `gaussian[σ]`, `eccentricity[p]`, with
  RIVET's defaults for empty brackets) from the points or the metric space.
  `rivetPresentation(text, { degree })` takes the text of a file, not
  `parseRivetInput`'s result, and its degree defaults to 0, as RIVET's
  `--homology`; both functions call the Rust crate's reader and need the
  module. The Rust crate `topolab-tda` offers the same module
  (`two_parameter`), RIVET files included (`parse_rivet_input`,
  `rivet_presentation`); a line given to `fiberedBarcode` by its angle or
  its direction is built by the crate's `Line::from_angle` or `Line::new`,
  so the npm package, the Python package and the crate return the same
  bits.

## [0.3.0] — first public release

### Added

- **Entry points.** `@topolab/tda` (the root), `@topolab/tda/ladder`
  (commutative ladders, a WebAssembly module of its own, experimental as a
  whole) and `@topolab/tda/experimental` (`prepareComplex`), plus the
  binaries `@topolab/tda/tda.wasm` and `@topolab/tda/ladder.wasm`
  for `load(source)`, and `@topolab/tda/package.json`.
- **Loading.** `load`, `unload`, `isLoaded` and `version` on the root and on
  `./ladder`; the functions that need the module throw until `load()` resolves.
- **Complexes.** Rips, Čech, Delaunay–Čech, alpha (weighted or unweighted),
  coupled alpha (2D), weak witness, k-fold cover, ellipsoid (Rips-type and
  Čech), wing, box and cubical complexes. `cechPersistence`,
  `alphaPersistence`, `kFoldCoverPersistence`, `ellipsoidRipsPersistence`,
  `ellipsoidCechPersistence`, `wingPersistence` and
  `boxFiltrationPersistence` build the complex and reduce it in one call.
- **Persistence.** `persistence` of any explicit complex, `ripsPersistence`
  (with cycle or cocycle representatives), `cubicalPersistence`,
  `zigzagPersistence` with `insertOp` and `removeOp`, and
  `volumeOptimalCycles`. The `coeff` option takes any prime `p` up to
  2^31 − 1 (`Z/p`); zigzag persistence is over Z/2.
- **Vineyards.** `vineyard(complex, frames)` follows persistence classes
  through a straight-line homotopy of values on a single complex, using the
  transposition update of Cohen-Steiner, Edelsbrunner, and Morozov
  (SoCG 2006), and returns vines as typed arrays of knots. `cubicalVineyard`
  follows the cubical diagrams of a sequence of images or volumes of the
  same shape, and `ripsVineyard` follows the Rips diagrams of a moving point
  cloud, each building one shared complex and assigning its values at every
  frame. All three take `coeff` (any prime `p` from 2 to 2^31 − 1, default
  2, reported in the result's `coeff`) and `representatives: { times, dims? }`,
  which returns one representative cycle over `Z/coeff` per persisting vine
  at each requested time in `[0, frames − 1]` (`VineyardRepresentatives`,
  `VineyardRepresentativesOptions`). Stable: checked against GUDHI 3.12
  (`SimplexTree`, `CubicalComplex` and `RipsComplex`) on 30 seeded inputs
  over `Z/2` and `Z/3` at every frame and at interpolated times between
  frames.
- **Diagrams.** `bettiNumbers`, `bettiCurve`, `persistenceLandscape`,
  `persistenceImage`, and the exact `diagramBottleneck` and
  `diagramWasserstein`.
- **Data.** Point clouds `{ coords, d }` (`pointCloud` converts nested
  arrays), images `{ values, shape }` in NumPy's axis order, complexes as
  typed arrays (`flatten`, `materialize`). Every result is plain data with no
  memory inside WebAssembly, except the handle of the experimental
  `prepareComplex`.
- **Errors.** `TypeError` or `RangeError` naming the parameter for a bad
  argument, and a `TypeError` naming the function and the key for an option
  the function does not take; `RangeError` with the engine's message for an
  input an engine refuses, and with a message that starts with
  `input too large:` for an input over a fixed size limit; `Error` for a
  failure inside an engine or a call before `load()`. Every entry of an array
  of numbers must be a number; typed arrays made in another realm are
  accepted. An input too large for the module's memory is a `RangeError` with
  `code: 'TOO_LARGE'` and a `details` object (types `CapacityError`,
  `CapacityDetails`); the instance is replaced before the error is thrown, so
  the next call needs no `load()`.
- **Runtimes.** ES modules only, no runtime dependencies. Node.js 22 or later,
  or a browser with WebAssembly SIMD, bulk memory and reference types.
- **Licence.** MIT (LICENSE); third-party notices in THIRD_PARTY_LICENSES.md.
