# topolab-tda

topolab TDA is topological data analysis in Rust. It builds a filtered complex from points or from an image, computes its persistent homology, and compares or summarises the diagrams. This package calls the Rust engine directly; it is the same code, the same functions and the same options as the npm package `@topolab/tda`, with NumPy arrays in and out.

## Install

```bash
pip install topolab-tda
```

It needs Python 3.10 or later and NumPy 1.23 or later, its only dependency. One wheel per platform serves every CPython from 3.10 on. Where no wheel fits, pip builds the package from its source distribution, which needs a Rust toolchain (1.85 or later).

| | Needs | Tested |
|---|---|---|
| Python | 3.10 or later | 3.10 (NumPy 1.23.5) and 3.14 (NumPy 2.5.5) |
| Operating systems | none beyond the above | macOS (arm64); **not** Linux, Windows or macOS x86-64 |

## First computation

```python
import topolab_tda as tda

# The corners of a unit square. The four components merge as the edges
# appear at distance 1; the loop they close is created then and is filled at
# the diagonal, 2^(1/2).
points = [[0, 0], [1, 0], [1, 1], [0, 1]]
diagram = tda.rips_persistence(points, max_dim=1)

print(diagram.scale)             # edge_length
print(diagram.pairs[0].tolist()) # [[0.0, 1.0], [0.0, 1.0], [0.0, 1.0], [0.0, inf]]
print(diagram.pairs[1].tolist()) # [[1.0, 1.4142135623730951]]
```

`pairs[k]` is an `(n, 2)` float64 array of `(birth, death)` rows for the homology of dimension `k`. A death of `inf` means the class still persists at the end of the computed filtration; with a finite cutoff, it may be destroyed at a larger scale. The comment after each `print` is what it prints. Rips values are edge lengths, twice the radius of the balls (see [Filtrations and scales](https://topolab.ai/tda/docs/concepts/filtrations-and-scales/)).

## Conventions

- A point cloud is an `(n, d)` array, or anything `numpy.asarray` reads as one, or a `PointCloud`; a distance matrix is a `DistanceMatrix`. An image or a volume is an array in NumPy's order. Input is converted to float64 once.
- Options are keyword-only arguments with the npm package's defaults: `rips_persistence(points, max_dim=2, coeff=3)`.
- Results are frozen dataclasses of NumPy arrays, numbers and strings, with the npm package's fields in snake_case. A complex is `Complex` (`vertices`, `offsets`, `filtrations`, `scale`), a diagram `Diagram` (`pairs`, `scale`, `coeff`).
- Errors:
  - a wrong type is a `TypeError`;
  - a value out of range, NaN where none is accepted, or an input over one of the documented size limits is a `ValueError` whose message names the parameter (a size limit's message starts with `input too large:`);
  - a request the package can tell is too large before it allocates is a `MemoryError`: a size that overflows a buffer's capacity, and a list of zigzag operation objects whose packed copy would pass the 1 GiB conversion budget (pass a `PackedZigzag` instead); these are the npm package's `TOO_LARGE` refusals;
  - a failure inside an engine is a `RuntimeError`;
  - only an allocation that the operating system refuses in the middle of a computation ends the Python process: native Rust code cannot turn that into an exception.
- The engines release the GIL: calls in several threads run at once.

## What it computes

| Feature | Functions | Status |
|---|---|---|
| Alpha complex, unweighted or weighted (points in 3D) | `alpha_complex`, `alpha_persistence` | Stable |
| Rips complex, persistence and representatives | `rips_complex`, `rips_persistence` | Experimental |
| Čech and Delaunay–Čech complexes | `cech_complex`, `cech_persistence`, `delaunay_cech_complex` | Stable |
| Euclidean (weak) witness complex | `witness_complex` | Experimental |
| Cubical complexes of images and volumes, T- and V-constructions | `cubical_complex`, `cubical_persistence` | Stable (V-construction experimental) |
| Ellipsoid complex (Rips-type, a flag complex) | `ellipsoids`, `ellipsoid_rips_complex`, `ellipsoid_rips_persistence` | Experimental |
| Ellipsoidal Čech complex (a nerve) | `ellipsoid_cech_complex`, `ellipsoid_cech_persistence` | Experimental |
| Wing complex (2D, a flag complex) | `wings`, `wing_complex`, `wing_persistence` | Experimental |
| Box filtration (2D and 3D) | `box_filtration`, `box_filtration_persistence` | Experimental |
| k-fold cover complex (multicover, fixed k) | `k_fold_cover_complex`, `k_fold_cover_persistence` | Stable |
| Coupled alpha complex (2D) | `coupled_alpha_complex` | Experimental |
| Persistent homology of any explicit complex | `persistence` | Stable |
| Zigzag persistence | `zigzag_persistence`, `insert_op`, `remove_op` | Stable |
| Vineyards: the classes of a diagram followed through a homotopy of the values, of images and of moving point clouds | `vineyard`, `cubical_vineyard`, `rips_vineyard` | Stable |
| Commutative ladders CL(n): decomposition for n ≤ 4, interval approximation for any n | `topolab_tda.ladder` | Experimental |
| Bottleneck and Wasserstein distances, exact, with the matching | `diagram_bottleneck`, `diagram_wasserstein` | Stable |
| Betti numbers and curves, persistence landscapes, persistence images | `betti_numbers`, `betti_curve`, `persistence_landscape`, `persistence_image` | Experimental |
| Volume-optimal cycles ((n−1)-homology in Rⁿ) | `volume_optimal_cycles` | Experimental |
| Two-parameter persistence over Z/2: minimal presentations of function-Rips, degree-Rips and any bifiltration (one grade a cell or several) or FIRep, bigraded Betti numbers and the Hilbert function, barcodes along lines, coarsening onto RIVET's grid, RIVET's input files | `function_rips_presentation`, `degree_rips_presentation`, `bifiltration_presentation`, `firep_presentation`, `bigraded_betti`, `fibered_barcode`, `coarsen_presentation`, `parse_rivet_input`, `rivet_presentation` | Experimental |
| Prepared complexes | `prepare_complex` (`topolab_tda.experimental`) | Experimental |
| Augmented arrangement (barcodes along many lines of a two-parameter module) | `augmented_arrangement` (`topolab_tda.experimental`) | Experimental |

Persistence takes coefficients in Z/p for every prime p up to 2^31 − 1 (default 2); zigzag and two-parameter persistence are over Z/2. The labels are the npm package's: a stable function is tested against the independent references named in [Numerical contracts](https://topolab.ai/tda/docs/concepts/numerical-contracts/) and kept; an experimental one can change its options, defaults or result shape in any release. A 0.x version promises no compatibility under semantic versioning.

## Documentation

- [Documentation](https://topolab.ai/tda/docs/)
- [Getting started](https://topolab.ai/tda/docs/getting-started/)
- [References](https://topolab.ai/tda/docs/references/)

Each function's docstring gives its parameters, its result, its refusals and the papers it follows.

## Security

Please report security issues privately, not in a public issue, by email to security@topolab.ai.

## Licence

`MIT AND BSL-1.0`. topolab's code is MIT, "Copyright (c) 2026 topolab", and the full text is the `LICENSE` file in the package. The network simplex behind `diagram_wasserstein` and `diagram_bottleneck` is derived from LEMON, under the Boost Software License 1.0. The notices of the third-party code the compiled module contains are in `THIRD_PARTY_LICENSES.md` in the package and at [topolab.ai/licenses/](https://topolab.ai/licenses/).
