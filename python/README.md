# topolab-tda

topolab TDA is topological data analysis in Rust. It builds a filtered complex from points or from an image, computes its persistent homology, and compares or summarises the diagrams. This package calls the Rust engine directly; it is the same code, the same functions and the same options as the npm package `@topolab/tda`, with NumPy arrays in and out.

## Install

```bash
pip install topolab-tda==0.4.0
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
| order-k Delaunay mosaic (multicover, fixed k) | `order_k_delaunay_mosaic`, `order_k_delaunay_mosaic_persistence` | Stable |
| Chromatic and coupled alpha (2D and 3D) | `chromatic_alpha_complex`, `coupled_alpha_complex`, `color_subcomplex` (use `layers` for nested layers) | Experimental |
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

## Two-parameter persistence

A two-parameter module is carried by its minimal presentation. `function_rips_presentation`, `degree_rips_presentation`, `bifiltration_presentation` and `firep_presentation` compute one (in `degree=1` by default), `bigraded_betti` and `fibered_barcode` read it:

```python
import topolab_tda as tda

# Four corners of a unit square, and its centre with a larger function value.
points = [[0, 0], [1, 0], [1, 1], [0, 1], [0.5, 0.5]]
values = [0, 0, 0, 0, 1]
p = tda.function_rips_presentation(points, values)

print(p.degree)                       # 1
print(p.xs.tolist(), p.ys.tolist())   # [0.0, 1.0] [1.0, 1.4142135623730951]
print(p.generators.tolist())          # [[0, 0]]
print(p.relations.tolist())           # [[1, 0], [0, 1]]

# H1: the square's loop is created at (value 0, distance 1), and filled in
# at (1, 1) through the centre and at (0, 2^(1/2)) by the diagonals.
b = tda.bigraded_betti(p)
print(b.b0.tolist())                  # [[0.0, 1.0]]
print(b.b1.tolist())                  # [[1.0, 1.0], [0.0, 1.4142135623730951]]
print(b.hilbert.tolist())             # [[1, 0], [0, 0]]

# Up the line at value 0, the loop persists from distance 1 until 2^(1/2).
bar = tda.fibered_barcode(p, {"point": (0, 0), "angle": 90})
print(bar.pairs.tolist())             # [[1.0, 1.4142135623730951]]
print(bar.point, bar.direction)       # (0.0, 0.0) (0.0, 1.0)
```

- A `Presentation` holds `xs` and `ys`, the distinct coordinates of the grades, increasing; `generators` and `relations`, `(n, 2)` arrays of `(x index, y index)` into them; `offsets` and `rows` (relation `j` is the sum of the generators `rows[offsets[j]:offsets[j + 1]]`); and `degree`.
- `bigraded_betti` gives `b0`, `b1` and `b2`, the grades of the generators, of the relations and of the relations among relations, as `(n, 2)` float64 arrays with multiplicity, and `hilbert`, a `(len(ys), len(xs))` array: `hilbert[iy, ix]` is the dimension of the module at `(xs[ix], ys[iy])`, and up to the next grid line on either axis.
- `fibered_barcode` takes a line as a dict or a `SliceLine` with `point` and either `direction` (non-negative, not zero) or `angle` (degrees from the first axis, 0 to 90), or a list of lines, and gives a `FiberedBarcode` (a list for a list): `pairs`, an `(n, 2)` array of `(birth, death)` in the line's parameter `t`, the point of the line at `t` being `point + t * direction`; `point` and `direction`, the line the engine built, `direction` a unit vector. The Rust crate builds the line, so the barcode is the npm package's, bit for bit.

`rivet_presentation` takes the text of a RIVET input file and gives the module RIVET builds from it. Its `degree` defaults to the file's `--homology`, and to 0 without it, as in RIVET, where the other presentation functions default to 1; a `degree` given overrides the file, as RIVET's `-H` does. `--xbins` and `--ybins` in the file coarsen the module as RIVET does. `parse_rivet_input` gives the file's data, as a `RivetInput`; a file that does not follow RIVET's documentation is refused with a `TypeError` (a value of the wrong kind) or a `ValueError` (a wrong count, an index out of range), the message naming the line:

```python
# RIVET's FIRep example: the boundary of a triangle present from (0, 0),
# filled in at (1, 0) and at (0, 1).
text = """--datatype firep
2 3 3
1 0 ; 0 1 2
0 1 ; 0 1 2
0 0 ; 1 2
0 0 ; 0 2
0 0 ; 0 1
"""
r = tda.parse_rivet_input(text)
print(r.datatype, r.firep.low_rank)   # firep 3

q = tda.rivet_presentation(text, degree=1)
print(tda.bigraded_betti(q).b1.tolist())  # [[1.0, 0.0], [0.0, 1.0]]
print(tda.bigraded_betti(q).b2.tolist())  # [[1.0, 1.0]]
print(tda.rivet_presentation(text).degree)  # 0
print(tda.rivet_presentation("--homology 1\n" + text).degree)  # 1
```

For barcodes along many lines, `topolab_tda.experimental.augmented_arrangement` builds RIVET's augmented arrangement once; its `fibered_barcode` gives the same arrays as `fibered_barcode(presentation, lines)`. It holds native memory until the `with` block ends (or `dispose()`); the barcodes it gives are copies:

```python
from topolab_tda import experimental

# Twelve points on a ring, with function values 0, 1, 2 in turn.
ring = [[0, 2], [1, 1.7], [1.7, 1], [2, 0], [1.7, -1], [1, -1.7],
        [0, -2], [-1, -1.7], [-1.7, -1], [-2, 0], [-1.7, 1], [-1, 1.7]]
p = tda.function_rips_presentation(ring, [i % 3 for i in range(12)])
lines = [{"point": (0, 0), "angle": 30}, {"point": (1, 0), "angle": 90}, {"point": (0, 2), "angle": 0}]
with experimental.augmented_arrangement(p) as a:
    print(a.anchors.shape, a.cells, a.templates)  # (6, 2) 9 6
    from_cells = [b.pairs.tolist() for b in a.fibered_barcode(lines)]
print(from_cells == [b.pairs.tolist() for b in tda.fibered_barcode(p, lines)])  # True
```

`anchors` is a `(k, 2)` array of grades, the least upper bounds of two incomparable grades whose order along a line decides the barcode. The number of cells grows with the square of the number of anchors: coarsen a large module first (`coarsen_presentation`).

## Documentation

- [Documentation](https://topolab.ai/tda/docs/)
- [Getting started](https://topolab.ai/tda/docs/getting-started/?lang=python), in Python
- [API reference](https://topolab.ai/tda/docs/api/?lang=python), in Python
- [Guides](https://topolab.ai/tda/docs/guides/alpha-complex/), each example in JavaScript and in Python
- [References](https://topolab.ai/tda/docs/references/)

Each function's docstring gives its parameters, its result, its refusals and the papers it follows.

## Security

Please report security issues privately, not in a public issue, by email to security@topolab.ai.

## Licence

`MIT AND BSL-1.0`. topolab's code is MIT, "Copyright (c) 2026 topolab", and the full text is the `LICENSE` file in the package. The network simplex behind `diagram_wasserstein` and `diagram_bottleneck` is derived from LEMON, under the Boost Software License 1.0. The notices of the third-party code the compiled module contains are in `THIRD_PARTY_LICENSES.md` in the package and at [topolab.ai/licenses/](https://topolab.ai/licenses/).
