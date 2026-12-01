---
title: API reference (Python)
description: Every function and class of the Python package topolab-tda, from its docstrings.
---

Every name of `topolab_tda`, `topolab_tda.ladder` and `topolab_tda.experimental`, generated from the
package's docstrings by `scripts/gen_python_api_reference.py`. The functions are grouped as in the
[JavaScript API reference](/api/js/); [Getting started (Python)](/python/getting-started/) gives the
conventions they share.

## Version

From `topolab_tda`, the twin of `@topolab/tda`.

Nothing to load: the compiled module is imported with the package.

### `version`

```py
def version() -> str
```

The version of the package and of its compiled module.

## Point clouds and objects

### `point_cloud`

```py
def point_cloud(rows: Any) -> PointCloud
```

A point cloud from one sequence of coordinates per point.

Every row must have the same positive length `d` and every coordinate must be a number. An `(n, d)` array is read row by row.

**Parameters**

- `rows`: The points, one row of `d` coordinates each.

**Returns**

- `PointCloud`: `coords` (float64, `n * d` values, row-major) and `d`.

**Raises**

- `TypeError`: A row that is not a sequence, or a coordinate that is not a number.
- `ValueError`: No row, an empty first row, or rows of different lengths.

### `materialize`

```py
def materialize(
    input: Any,
) -> Union[list[Simplex], list[VolumeOptimalCycle], list[RipsRepresentative]]
```

Objects from array results, for drawing small results.

A complex becomes a list of `Simplex` (same order, same vertex order); `VolumeOptimalCycles` a list of `VolumeOptimalCycle`; `RipsRepresentatives` a list of `RipsRepresentative`.

**Parameters**

- `input`: A complex (checked as `persistence` checks it: offsets must frame the vertices; closure and monotonicity are not checked), volume- optimal cycles or Rips representatives.

**Returns**

- `list`

**Raises**

- `TypeError`: Anything else.
- `ValueError`: Offsets that do not frame the vertices, or an empty simplex.

### `flatten`

```py
def flatten(simplices: Sequence[Any], scale: Scale = 'value') -> Complex
```

A list of simplices as a `Complex`: the inverse of `materialize` on a complex, for handing object lists to the functions that take a complex.

The order of the simplices is kept and each simplex's vertices are sorted. Vertex ids must be integers that fit 32 bits, distinct within a simplex, and values numbers; anything else is refused rather than truncated.

**Parameters**

- `simplices`: `Simplex` objects, or `(vertices, filtration)` pairs.
- `scale`: The scale of the result.

**Returns**

- `Complex`

**Raises**

- `TypeError`: A simplex without vertices or a filtration, or an entry that is not a number.
- `ValueError`: A vertex id that is not a 32-bit integer, or a vertex listed twice in one simplex.

## Complexes

Each returns a filtered complex as arrays with the scale its values measure (`Complex`), simplices in the documented order: value, then dimension, then lexicographic on the increasing vertex lists, each simplex listing its vertices in increasing order. Read the scale before comparing values across builders.

### `rips_complex`

```py
def rips_complex(points: Any, *, max_edge_length: float, max_simplex_dim: int = 3) -> Complex
```

The Vietoris–Rips complex of a point cloud or of a distance matrix.

Every point is a vertex at 0, every pair at distance `<= max_edge_length` an edge at that distance, every clique of up to `max_simplex_dim + 1` points a simplex at its longest edge. Built by the Rust core (clique enumeration over a sorted neighbour graph); distances in double precision in GUDHI's order, so the values are GUDHI's `Rips_complex`'s, bit for bit. A distance matrix is read in its strict lower triangle; none of its entries may be NaN or negative (`inf` is an absent edge). Complexes above 2^25 simplices are refused.

**Parameters**

- `points`: A point cloud (an `(n, d)` array or a `PointCloud`) or a `DistanceMatrix`.
- `max_edge_length`: The largest edge kept, positive (`inf` keeps every pair).
- `max_simplex_dim`: The largest simplex dimension, a non-negative integer.

**Returns**

- `Complex`: On the `'edge_length'` scale.

**Raises**

- `TypeError`: An input that is neither a point cloud nor a distance matrix.
- `ValueError`: Non-finite coordinates, two points whose squared distance overflows double precision (rescale them), a negative or NaN distance, an option out of range, or a complex above the size limit (the message starts with `input too large:`).

### `cech_complex`

```py
def cech_complex(points: Any, *, max_radius: float, max_simplex_dim: int = 3) -> Complex
```

The Čech complex of a point cloud of at least 2 points.

Every vertex set whose smallest enclosing ball has radius `<= max_radius`, up to `max_simplex_dim`, valued by that radius (exact geometry; scale `'radius'`). It grows combinatorially; `cech_persistence` computes its diagram from the far smaller Delaunay–Čech complex for points in dimension 1 to 3. Where the input's ties are not exact in double precision, rounding can put a face a few ulps above a coface, and the builder raises such a coface to its faces' values (a face is never lowered), so the result is a filtration `persistence` accepts. Complexes above 2^25 simplices are refused while they are built.

**Parameters**

- `points`: A point cloud of at least 2 points.
- `max_radius`: The largest radius of a smallest enclosing ball, positive (`inf` allowed).
- `max_simplex_dim`: The largest simplex dimension, a non-negative integer.

**Returns**

- `Complex`: On the `'radius'` scale.

**Raises**

- `ValueError`: Fewer than 2 points, non-finite coordinates, an option out of range, or a complex above the size limit (`input too large:`).

### `delaunay_cech_complex`

```py
def delaunay_cech_complex(
    points: Any,
    *,
    max_radius: float,
    max_simplex_dim: int = 3,
    flat_tolerance: Optional[float] = None,
) -> FlattenableComplex
```

The Delaunay–Čech complex of points in dimension 1, 2 or 3.

Every face of the Delaunay triangulation, valued by the radius of the smallest ball enclosing its vertices (for a simplex of both complexes the value `cech_complex` gives it, bit for bit; scale `'radius'`). Its diagram is the Čech complex's, from a far smaller complex. Repeated points keep their first copy. Cospherical points are triangulated by exact predicates with a symbolic perturbation of fixed priority, so the complex is a pure function of the input.

**Parameters**

- `points`: A point cloud in dimension 1, 2 or 3.
- `max_radius`: The largest enclosing-ball radius kept, positive (`inf` keeps the whole triangulation).
- `max_simplex_dim`: The largest simplex dimension, a non-negative integer.
- `flat_tolerance`: Opt-in flattening, a finite number `>= 0`; default off. A cloud in 2 or 3 dimensions of full exact affine rank whose least-squares line (tried first) or plane moves no point farther than `flat_tolerance` times its extent (the largest distance from the centroid) is projected onto it, and the result is the exact Delaunay–Čech complex of the projected points, with `flattened`. Exactly flat input is never changed.

**Returns**

- `FlattenableComplex`

**Raises**

- `ValueError`: Points not in dimension 1 to 3, non-finite coordinates, or an option out of range.

### `alpha_complex`

```py
def alpha_complex(
    points: Any,
    *,
    weights: Optional[Any] = None,
    max_squared_radius: float = inf,
    flat_tolerance: Optional[float] = None,
) -> FlattenableComplex
```

The (weighted) alpha complex of points in three dimensions, over their exact regular triangulation.

Values are squared radii (scale `'squared_radius'`), a vertex at minus its weight. Of the points at one position the heaviest is the vertex (the smallest index on a tie); the others are hidden, as are points whose power cell is empty. Without a cutoff, near-degenerate input can end with astronomically large values for the last tetrahedra, genuine values but rarely wanted; the filtration is monotone, so a cutoff leaves a closed complex.

**Parameters**

- `points`: A point cloud in three dimensions.
- `weights`: The weight of each point, a squared radius (finite, non-negative): the regular triangulation's weight. Default all 0, the unweighted alpha complex.
- `max_squared_radius`: Drop the simplices valued above this squared radius, positive (`inf` keeps all).
- `flat_tolerance`: Opt-in flattening, a finite number `>= 0`; default off. A cloud of full exact affine rank whose least-squares line (tried first) or plane moves no point farther than `flat_tolerance` times its extent is projected onto it, and the result is the exact (weighted) alpha complex of the projected points, weights unchanged, with `flattened`. Exactly flat input is never changed.

**Returns**

- `FlattenableComplex`

**Raises**

- `ValueError`: Points not in three dimensions, non-finite coordinates, a weight that is negative or not finite, or an option out of range.

### `coupled_alpha_complex`

```py
def coupled_alpha_complex(
    points: Any,
    *,
    colors: Any,
    max_squared_radius: float = inf,
    max_simplex_dim: int = 3,
) -> Complex
```

The coupled alpha complex of a planar two-colour point cloud [@reani-and-bobrowski-2021], Def. 3.1: the nerve of the sets `B(p, r) ∩ Vor(p, points of p's colour)` (closed balls cut by each colour's own Voronoi cells).

A simplex enters at the smallest squared radius at which its vertices' sets meet (scale `'squared_radius'`). The simplices whose vertices all have colour 0 form the alpha complex of the survivors, with that complex's values up to rounding, and the whole complex has, at every radius, the homotopy type of the union of all the balls, so the two rows of a commutative ladder come from one call. Vertex ids are input indices, coincident points included. No flag completion and no perturbation.

Bounded by design: at most 24 points and simplices up to dimension 3, each birth found by enumerating every candidate minimizer of a planar convex problem in IEEE binary128 (in software). Cell membership uses a relative tolerance of 1e-12 after the input is translated and scaled to unit size.

**Parameters**

- `points`: A point cloud in two dimensions, at most 24 points.
- `colors`: One colour per point: 0 for a survivor, 1 for a deleted point.
- `max_squared_radius`: Inclusive cutoff on the squared radius, non-negative (0 keeps the vertices and the simplices of coincident points).
- `max_simplex_dim`: The largest simplex dimension, an integer from 0 to 3.

**Returns**

- `Complex`

**Raises**

- `ValueError`: Points not in two dimensions, more than 24 points, a colour that is not 0 or 1, or an option out of range.

### `witness_complex`

```py
def witness_complex(
    points: Any,
    *,
    landmarks: int,
    max_squared_relaxation: float,
    max_simplex_dim: int = 3,
) -> Complex
```

The Euclidean (relaxed weak) witness complex of a point cloud [@de-silva-and-carlsson-2004], relaxed as in [@boissonnat-guibas-and-oudot-2009], on squared distances.

A set of landmarks is a simplex at the smallest `a <= max_squared_relaxation` at which it and its faces are a-witnessed, a witness w a-witnessing it when its squared distance to the farthest of them is at most `a` more than its squared distance to the nearest other landmark (scale `'squared_relaxation'`). Landmarks are chosen by deterministic farthest-point sampling; vertex ids index the landmarks in selection order, not the input points. The strong witness complex is not implemented.

**Parameters**

- `points`: A point cloud.
- `landmarks`: The number of landmarks, a positive integer.
- `max_squared_relaxation`: The largest relaxation `a` (a squared length), non-negative.
- `max_simplex_dim`: The largest simplex dimension, a non-negative integer.

**Returns**

- `Complex`

**Raises**

- `ValueError`: Non-finite coordinates, two points whose squared distance overflows (rescale them), or an option out of range.

### `k_fold_cover_complex`

```py
def k_fold_cover_complex(
    points: Any,
    *,
    k: int,
    max_squared_radius: float = inf,
    max_simplex_dim: int = 3,
) -> KFoldCoverComplex
```

The k-fold cover complex of unweighted points in three dimensions.

The order-k Delaunay mosaic filtered by the squared radius function (scale `'squared_radius'`), the exact nerve of the k-fold cover, so its persistence is the k-fold cover's [@edelsbrunner-and-osang-2018]. `k = 1` is the alpha complex. The input must be genuinely three-dimensional and must not repeat a point; exactly cospherical input that makes two order-k sites coincide (an integer grid from `k = 2`) is refused: perturb it. The mosaic is a pure function of the input. Vertex ids index `mosaic_vertices`, not the input points.

**Parameters**

- `points`: A point cloud in three dimensions, at least `k + 3` points.
- `k`: The cover multiplicity, a positive integer.
- `max_squared_radius`: Drop the simplices valued above this squared radius, positive (`inf` keeps all).
- `max_simplex_dim`: The largest simplex dimension, a non-negative integer.

**Returns**

- `KFoldCoverComplex`: The complex, the k-subset of the input each vertex stands for, and the diagnostics.

**Raises**

- `ValueError`: Points not in three dimensions, too few points, a repeated point, degenerate or cospherical input, or an option out of range.

### `ellipsoid_rips_complex`

```py
def ellipsoid_rips_complex(
    points: Any,
    *,
    neighbors: int,
    axes: Union[float, Literal['pca']],
    max_edge_length: Optional[float] = None,
    max_simplex_dim: int = 2,
) -> Complex
```

The Rips-type ellipsoid complex of points in two or three dimensions [@canova-et-al].

Each point gets an ellipsoid from a local PCA frame, an edge appears when two ellipsoids first touch, and higher simplices come from flag expansion: a flag complex, as the paper builds it (Definition 2.2), not a nerve. Values are twice the birth radius, on the Rips scale (`'edge_length'`), so `axes=1` (balls) reproduces `rips_complex`. Complexes above 2^25 simplices are refused. Without `max_edge_length`, or with one at which the centroid of the points lies in every ellipsoid, the count of every set of at most `max_simplex_dim + 1` points is checked before any pair is solved.

**Parameters**

- `points`, `neighbors`, `axes`: As `ellipsoids`.
- `max_edge_length`: Drop the simplices valued above this edge length, positive (`inf` keeps all). Default none: no cutoff.
- `max_simplex_dim`: The largest simplex dimension, a non-negative integer.

**Returns**

- `Complex`

**Raises**

- `ValueError`: As `ellipsoids`, or a complex above the size limit (`input too large:`).

### `ellipsoid_cech_complex`

```py
def ellipsoid_cech_complex(
    points: Any,
    *,
    neighbors: int,
    axes: Union[float, Literal['pca']],
    max_radius: Optional[float] = None,
    max_simplex_dim: int = 2,
) -> Complex
```

The ellipsoidal Čech complex, a nerve [@giunti-hill-and-ye].

The ellipsoids of `ellipsoid_rips_complex`, but a simplex enters only when the ellipsoids of all its vertices share a point, at the smallest radius at which they do (scale `'radius'`). The ellipsoids are convex, so the cover is good and the nerve lemma applies: its persistence is the persistence of the growing union of ellipsoids. It is a subcomplex of `ellipsoid_rips_complex` on the same input, each shared simplex entering no earlier here (at half the value, on the radius scale), and `axes=1` reproduces `cech_complex`, simplex for simplex, with values equal to within a few ulps (measured to 1.8e-16 in 2D and 3.0e-16 in 3D). Complexes above 2^25 simplices are refused while they are built.

**Parameters**

- `points`, `neighbors`, `axes`: As `ellipsoids`.
- `max_radius`: Drop the simplices valued above this radius, positive (`inf` keeps all). Default none: every triple reaches the solver, so pass one.
- `max_simplex_dim`: The largest simplex dimension, a non-negative integer.

**Returns**

- `Complex`

**Raises**

- `ValueError`: As `ellipsoids`, or a complex above the size limit (`input too large:`).

### `wing_complex`

```py
def wing_complex(
    points: Any,
    *,
    q: float,
    theta: float,
    normals: Any,
    max_epsilon: float = inf,
    max_simplex_dim: int = 3,
) -> Complex
```

The curvature-adaptive wing complex of a planar point cloud, a flag complex (not a nerve) [@weng-and-zhao-2026].

Pair births are analytic; the 1-skeleton is expanded to a flag complex by the Rust core. Values on the wing scale ε (`'epsilon'`).

**Parameters**

- `points`, `q`, `theta`, `normals`: As `wings`.
- `max_epsilon`: Drop the edges that enter above this ε, positive.
- `max_simplex_dim`: The largest simplex dimension, a non-negative integer.

**Returns**

- `Complex`

**Raises**

- `ValueError`: As `wings`.

### `box_filtration`

```py
def box_filtration(
    points: Any,
    *,
    step_size: float,
    growth: float,
    max_steps: Optional[int] = None,
    max_simplex_dim: int = 3,
    boxes: bool = False,
) -> BoxFiltration
```

The box filtration of points in two or three dimensions, a nerve [@alvarado-gupta-and-krishnamoorthy].

Every point starts as a degenerate box and grows, a step at a time, inside the ℓ∞ ball of radius `j * step_size` around itself (scale `'growth_radius'`), following the paper's rule: growth is worth taking when it covers other points (each worth `growth`) for less than it costs in added width (each unit worth `1 - growth`). Simplices enter when their boxes first intersect; boxes have the Helly property, so the flag complex of the intersection graph is the nerve.

Every value is a multiple of `step_size`: compare diagrams only at equal `step_size`. Deterministic, bit for bit: the steps are integer and the intersection tests exact. Duplicate, collinear and coincident points are accepted. The build holds every box at every step, whether or not `boxes` returns them: `(num_steps + 1) * n * 2d` box coordinates of 2^28 or more are refused (a larger `step_size` or a smaller `max_steps` takes fewer steps).

**Parameters**

- `points`: A point cloud in two or three dimensions.
- `step_size`: π > 0, finite: the growth increment and the grid of values.
- `growth`: The growth aggressiveness, in [0, 1]: 0 never grows (the discrete complex); 1 grows every box to its whole neighbourhood (the ℓ∞ Rips filtration on the grid). The paper's experiments use about 0.5.
- `max_steps`: Stop after this many steps, a positive integer. Default: the paper's m, the first step whose neighbourhood covers the whole cloud.
- `max_simplex_dim`: The largest simplex dimension, a non-negative integer.
- `boxes`: Also return every box at every step.

**Returns**

- `BoxFiltration`

**Raises**

- `ValueError`: Points not in 2 or 3 dimensions, non-finite coordinates, an option out of range, or too many box coordinates (`input too large:`).

### `cubical_complex`

```py
def cubical_complex(image: Any) -> CubicalComplex
```

Every cell of the cubical complex of an image or a volume, T-construction: each value on a top-dimensional cell, every lower cell at the smallest value of the top cells containing it. By the Rust core: the cells, values and order of GUDHI's `Bitmap_cubical_complex`.

**Parameters**

- `image`: The values, an array of 1 to 16 axes in NumPy's order, all finite.

**Returns**

- `CubicalComplex`

**Raises**

- `ValueError`: A value that is not finite or more than 16 axes.

## Shapes for drawing

### `ellipsoids`

```py
def ellipsoids(
    points: Any,
    *,
    neighbors: int,
    axes: Union[float, Literal['pca']],
) -> list[EllipsoidGeometry]
```

The ellipsoids the two ellipsoid complexes fit at every point (the same fitting, so a drawing matches the complex).

**Parameters**

- `points`: A point cloud in two or three dimensions, at least 2 points.
- `neighbors`: The local PCA neighbourhood size, an integer `>= 2` (it counts the point itself and is clamped to the number of points).
- `axes`: The semi-axes [@canova-et-al], §2.1: a tangent-to-normal ratio `q >= 1` (the `d - 1` tangent semi-axes have length 1, the normal one `1/q`), or `'pca'`, the semi-axes from the normalized local singular values with a 1e-4 floor (the paper's Appendix 8.1).

**Returns**

- `list of EllipsoidGeometry`: One per point: `center` (the point itself), `frame` (`(d, d)`, one row per principal axis in descending order of local variance) and `semi_axes` (descending, `semi_axes[0] == 1`).

**Raises**

- `ValueError`: Points not in 2 or 3 dimensions, fewer than 2 points, or an option out of range.

### `wings`

```py
def wings(points: Any, *, q: float, theta: float, normals: Any) -> list[WingGeometry]
```

The wings `wing_complex` builds, for drawing them; the same normals the complex uses, so a drawing matches the diagram.

Estimated normals carry the failure modes the source paper [@weng-and-zhao-2026] does not address (it works with exact normals): at an inflection the wing can point the wrong way, noise can reverse a wing, and k has to sit between the noise and the feature scale.

**Parameters**

- `points`: A point cloud in two dimensions, at least 2 points.
- `q`: The spine ratio (spine half-length over wing length), in [0, 1].
- `theta`: The wing angle θ, in (0, π/2].
- `normals`: The unit normal at every point (an `(n, 2)` array or `[x0, y0, x1, y1, …]`), or the number of nearest neighbours (an integer `>= 2`) from which to estimate them by an osculating-circle fit ([@weng-and-zhao-2026], Eq. 3.1).

**Returns**

- `list of WingGeometry`: `normal_source` is `'supplied'` (the caller's, normalised), `'osculating'` (the fit), `'tangent'` (the fit was singular or its radius exceeded 1e6 times the local scale, so the 90° rotation of the PCA tangent pointing away from the neighbourhood centroid) or `'isolated'` (no neighbours: `+e_x`, a placeholder).

**Raises**

- `ValueError`: Points not in two dimensions, fewer than 2 points, or an option out of range.

## Persistence

Each returns a diagram `Diagram(pairs, scale, coeff)`, `pairs[k]` the pairs of Hₖ as an `(n, 2)` array of `(birth, death)` rows, essential classes with `death = inf`. A builder's `…_persistence` function builds and reduces in one call and takes the builder's options plus `coeff`, `complex` and `min_persistence`.

### `persistence`

```py
def persistence(complex: Any, *, coeff: int = 2, min_persistence: float = 0) -> Diagram
```

The persistence diagram of a filtered simplicial complex.

The complex is one a builder returned, or one the caller builds: any object or mapping with `vertices`, `offsets` and `filtrations` (`scale` is read when present, `'value'` otherwise). It must be closed (every face of every simplex listed, its vertices included) and monotone (no face valued above a coface); no simplex may be listed twice or list a vertex twice, and no value may be NaN (`inf`, `-inf` and `-0.0` are fine). Vertex ids are any 32-bit integers; vertex order within a simplex and simplex order do not matter.

The Rust core puts the simplices in the documented order and its reducer computes the pairs over Z/`coeff` in every dimension up to the complex's top one (an empty complex has an empty diagram). Within a dimension the finite pairs come in the order of their death simplex, then the essential classes in the order of their birth simplex.

**Parameters**

- `complex`: The complex: `vertices` (32-bit integer ids), `offsets` (CSR, `count + 1` entries) and `filtrations` (one value per simplex).
- `coeff`: The prime `p` of the coefficient field Z/p, from 2 to 2^31 − 1.
- `min_persistence`: Leave out the finite pairs with `death - birth <= min_persistence`; essential pairs are always kept. A finite number `>= 0`.

**Returns**

- `Diagram`: `pairs[k]` for every dimension up to the complex's top one, on the complex's `scale`.

**Raises**

- `TypeError`: A complex without the three arrays, or entries that are not numbers.
- `ValueError`: A complex that is not closed or not monotone, a duplicate simplex or vertex, a NaN value, an offset that does not frame the vertices, or an option out of range; the message names the simplex or option.

### `rips_persistence`

```py
def rips_persistence(
    points: Any,
    *,
    max_dim: int = 1,
    max_edge_length: float = inf,
    coeff: int = 2,
    representatives: Union[bool, dict[str, Any]] = False,
    min_persistence: float = 0,
) -> RipsPersistence
```

The Vietoris–Rips persistence diagram of a point cloud or a distance matrix, H₀ up to dimension `max_dim`.

Computed by the Rust core without building the complex: persistent cohomology with clearing, implicit coboundaries and apparent pairs, after Ripser [@bauer-2021], with an edge collapse before H₂ and up. Distances are computed in double precision in GUDHI's order, so the diagram is GUDHI's, value for value, on dimensions 0 to `max_dim`. A distance matrix is read in its strict lower triangle; `inf` entries are absent edges and no entry may be NaN or negative. Within a dimension the pairs come in the engine's order. The Rips key holds the colex index of a simplex's vertices off its longest edge in 32 bits, so C(n, `max_dim`) must be below 2^32 for n points (at most 2,954 points at `max_dim` 3, 52 at 9); a larger input is refused.

With `representatives`, the pairs (the same multiset; the order within a dimension may differ) come with a representative cycle or cocycle each, computed on the uncollapsed filtration; past a working column of 256 MiB, cocycles are refused and cycles are computed on the collapsed filtration instead.

**Parameters**

- `points`: A point cloud (an `(n, d)` array or a `PointCloud`) or a `DistanceMatrix`.
- `max_dim`: The highest homology dimension, an integer from 0 to 9.
- `max_edge_length`: Keep the simplices of diameter `<= max_edge_length`, non-negative. The default `inf` cuts the filtration at the enclosing radius, past which every Rips complex is a cone, so no pair is lost.
- `coeff`: The prime `p` of the coefficient field Z/p, from 2 to 2^31 − 1.
- `representatives`: `True` for a representative cycle of every finite pair, or a dict with `kind` (`'cycles'`, default, or `'cocycles'`: for every pair, essential ones included, the reduction column of the cohomology pass, as ripser.py's `do_cocycles`) and `dims` (the homology dimensions to return representatives for; default every dimension up to `max_dim`). The representatives of the pairs `min_persistence` leaves out are left out too.
- `min_persistence`: Leave out the finite pairs with `death - birth <= min_persistence`; essential pairs are always kept. A finite number `>= 0`.

**Returns**

- `RipsPersistence`: The diagram on the `'edge_length'` scale, with `representatives` when asked for.

**Raises**

- `TypeError`: An input that is neither a point cloud nor a distance matrix.
- `ValueError`: Non-finite coordinates, two points whose squared distance overflows (rescale them), a negative or NaN distance, an option out of range, or an input over a size limit (the message starts with `input too large:`).

### `cech_persistence`

```py
def cech_persistence(
    points: Any,
    *,
    max_radius: float,
    max_simplex_dim: int = 3,
    coeff: int = 2,
    complex: bool = False,
    min_persistence: float = 0,
) -> BuilderPersistence
```

The persistence of the Čech complex of a point cloud (`cech_complex`), built and reduced in one call.

For points in dimension 1 to 3 it is computed on the Delaunay–Čech complex, whose diagram is the Čech complex's [@bauer-and-edelsbrunner-2017], and `complex=True` returns that complex; above dimension 3 on the full Čech complex. Homology up to `max_simplex_dim`; in that top dimension a truncated full Čech complex has classes only the truncation creates, the Delaunay–Čech complex none once `max_simplex_dim` reaches the point dimension.

**Parameters**

- `points`: A point cloud of at least 2 points.
- `max_radius`: The largest radius of a smallest enclosing ball, positive.
- `max_simplex_dim`: The largest simplex dimension, a non-negative integer.
- `coeff`: The prime `p` of the coefficient field Z/p, from 2 to 2^31 − 1.
- `complex`: Also return the complex, as the builder returns it.
- `min_persistence`: Leave out the finite pairs with `death - birth <= min_persistence` (GUDHI's `min_persistence`); essential pairs are always kept. A finite number `>= 0`; `1e-12` removes the bars one ulp long that rounding leaves on symmetric input such as a lattice.

**Returns**

- `BuilderPersistence`: On the `'radius'` scale.

**Raises**

- `ValueError`: As `cech_complex`.

### `alpha_persistence`

```py
def alpha_persistence(
    points: Any,
    *,
    weights: Optional[Any] = None,
    max_squared_radius: float = inf,
    flat_tolerance: Optional[float] = None,
    coeff: int = 2,
    complex: bool = False,
    min_persistence: float = 0,
) -> AlphaPersistence
```

The persistence of `alpha_complex`, built and reduced in one call: homology up to dimension 3.

**Parameters**

- `points`, `weights`, `max_squared_radius`, `flat_tolerance`: As `alpha_complex`.
- `coeff`: The prime `p` of the coefficient field Z/p, from 2 to 2^31 − 1.
- `complex`: Also return the complex, as the builder returns it.
- `min_persistence`: Leave out the finite pairs with `death - birth <= min_persistence` (GUDHI's `min_persistence`); essential pairs are always kept. A finite number `>= 0`; `1e-12` removes the bars one ulp long that rounding leaves on symmetric input such as a lattice.

**Returns**

- `AlphaPersistence`: On the `'squared_radius'` scale; `flattened` when `flat_tolerance` flattened the input.

**Raises**

- `ValueError`: As `alpha_complex`.

### `k_fold_cover_persistence`

```py
def k_fold_cover_persistence(
    points: Any,
    *,
    k: int,
    max_squared_radius: float = inf,
    max_simplex_dim: int = 3,
    coeff: int = 2,
    complex: bool = False,
    min_persistence: float = 0,
) -> BuilderPersistence
```

The persistence of `k_fold_cover_complex`, built and reduced in one call: homology up to `max_simplex_dim`.

**Parameters**

- `points`, `k`, `max_squared_radius`, `max_simplex_dim`: As `k_fold_cover_complex`.
- `coeff`: The prime `p` of the coefficient field Z/p, from 2 to 2^31 − 1.
- `complex`: Also return the complex, as the builder returns it.
- `min_persistence`: Leave out the finite pairs with `death - birth <= min_persistence` (GUDHI's `min_persistence`); essential pairs are always kept. A finite number `>= 0`; `1e-12` removes the bars one ulp long that rounding leaves on symmetric input such as a lattice.

**Returns**

- `BuilderPersistence`: On the `'squared_radius'` scale; `complex` is a `KFoldCoverComplex`.

**Raises**

- `ValueError`: As `k_fold_cover_complex`.

### `ellipsoid_rips_persistence`

```py
def ellipsoid_rips_persistence(
    points: Any,
    *,
    neighbors: int,
    axes: Union[float, Literal['pca']],
    max_edge_length: Optional[float] = None,
    max_simplex_dim: int = 2,
    coeff: int = 2,
    complex: bool = False,
    min_persistence: float = 0,
) -> BuilderPersistence
```

The persistence of `ellipsoid_rips_complex`, built and reduced in one call: homology up to `max_simplex_dim`.

**Parameters**

- `points`, `neighbors`, `axes`, `max_edge_length`, `max_simplex_dim`: As `ellipsoid_rips_complex`.
- `coeff`: The prime `p` of the coefficient field Z/p, from 2 to 2^31 − 1.
- `complex`: Also return the complex, as the builder returns it.
- `min_persistence`: Leave out the finite pairs with `death - birth <= min_persistence` (GUDHI's `min_persistence`); essential pairs are always kept. A finite number `>= 0`; `1e-12` removes the bars one ulp long that rounding leaves on symmetric input such as a lattice.

**Returns**

- `BuilderPersistence`: On the `'edge_length'` scale.

**Raises**

- `ValueError`: As `ellipsoid_rips_complex`.

### `ellipsoid_cech_persistence`

```py
def ellipsoid_cech_persistence(
    points: Any,
    *,
    neighbors: int,
    axes: Union[float, Literal['pca']],
    max_radius: Optional[float] = None,
    max_simplex_dim: int = 2,
    coeff: int = 2,
    complex: bool = False,
    min_persistence: float = 0,
) -> BuilderPersistence
```

The persistence of `ellipsoid_cech_complex`, built and reduced in one call: homology up to `max_simplex_dim`.

**Parameters**

- `points`, `neighbors`, `axes`, `max_radius`, `max_simplex_dim`: As `ellipsoid_cech_complex`.
- `coeff`: The prime `p` of the coefficient field Z/p, from 2 to 2^31 − 1.
- `complex`: Also return the complex, as the builder returns it.
- `min_persistence`: Leave out the finite pairs with `death - birth <= min_persistence` (GUDHI's `min_persistence`); essential pairs are always kept. A finite number `>= 0`; `1e-12` removes the bars one ulp long that rounding leaves on symmetric input such as a lattice.

**Returns**

- `BuilderPersistence`: On the `'radius'` scale.

**Raises**

- `ValueError`: As `ellipsoid_cech_complex`.

### `wing_persistence`

```py
def wing_persistence(
    points: Any,
    *,
    q: float,
    theta: float,
    normals: Any,
    max_epsilon: float = inf,
    max_simplex_dim: int = 3,
    coeff: int = 2,
    complex: bool = False,
    min_persistence: float = 0,
) -> BuilderPersistence
```

The persistence of `wing_complex`, built and reduced in one call: homology up to `max_simplex_dim`.

**Parameters**

- `points`, `q`, `theta`, `normals`, `max_epsilon`, `max_simplex_dim`: As `wing_complex`.
- `coeff`: The prime `p` of the coefficient field Z/p, from 2 to 2^31 − 1.
- `complex`: Also return the complex, as the builder returns it.
- `min_persistence`: Leave out the finite pairs with `death - birth <= min_persistence` (GUDHI's `min_persistence`); essential pairs are always kept. A finite number `>= 0`; `1e-12` removes the bars one ulp long that rounding leaves on symmetric input such as a lattice.

**Returns**

- `BuilderPersistence`: On the `'epsilon'` scale.

**Raises**

- `ValueError`: As `wing_complex`.

### `box_filtration_persistence`

```py
def box_filtration_persistence(
    points: Any,
    *,
    step_size: float,
    growth: float,
    max_steps: Optional[int] = None,
    max_simplex_dim: int = 3,
    boxes: bool = False,
    coeff: int = 2,
    complex: bool = False,
    min_persistence: float = 0,
) -> BuilderPersistence
```

The persistence of `box_filtration`, built and reduced in one call: homology up to `max_simplex_dim`. The step limit of `box_filtration` applies, with `boxes` true or false.

**Parameters**

- `points`, `step_size`, `growth`, `max_steps`, `max_simplex_dim`, `boxes`: As `box_filtration`.
- `coeff`: The prime `p` of the coefficient field Z/p, from 2 to 2^31 − 1.
- `complex`: Also return the complex, as the builder returns it.
- `min_persistence`: Leave out the finite pairs with `death - birth <= min_persistence` (GUDHI's `min_persistence`); essential pairs are always kept. A finite number `>= 0`; `1e-12` removes the bars one ulp long that rounding leaves on symmetric input such as a lattice.

**Returns**

- `BuilderPersistence`: On the `'growth_radius'` scale; `complex` is a `BoxFiltration`.

**Raises**

- `ValueError`: As `box_filtration`.

### `cubical_persistence`

```py
def cubical_persistence(
    image: Any,
    *,
    construction: Literal['T', 'V'] = 'T',
    coeff: int = 2,
    min_persistence: float = 0,
) -> Diagram
```

The sublevel-set persistence diagram of an image or a volume, homology up to the number of axes.

2-D and 3-D grids run the Rust core's union-find with Alexander duality (H₁ of volumes by a cohomology reduction over Z/`coeff`); other grids, up to 16 axes, run the reducer over their cells. The T diagram is GUDHI's bitmap complex's in every case, up to the sign of a zero on input holding both -0 and +0; within a dimension the pairs come in the engine's order. In 2-D the field does not change the diagram.

**Parameters**

- `image`: The values, an array of 1 to 16 axes in NumPy's order (a `height × width` image is `shape (height, width)`), all finite.
- `construction`: `'T'`: each value sits on a top-dimensional cell (pixel, voxel) and every lower cell enters at the smallest value among the top cells containing it. `'V'` (2-D only): each value sits on a vertex and every cell enters at the largest value among its vertices. The names of [@garin-et-al-2020].
- `coeff`: The prime `p` of the coefficient field Z/p, from 2 to 2^31 − 1.
- `min_persistence`: Leave out the finite pairs with `death - birth <= min_persistence`.

**Returns**

- `Diagram`: On the `'value'` scale.

**Raises**

- `ValueError`: A value that is not finite, more than 16 axes, `'V'` on a grid that is not 2-D, or an option out of range.

### `zigzag_persistence`

```py
def zigzag_persistence(
    ops: Union[Sequence[ZigzagOp], PackedZigzag],
    *,
    min_persistence: float = 0,
) -> ZigzagPersistence
```

Zigzag persistence of a sequence of insertions and removals of cells, by the FastZigzag conversion [@dey-and-hou-2022].

The zigzag becomes one ordinary filtration of the cone over a non-repetitive copy of it, reduced over Z/2 and read back as zigzag intervals. Homology up to the highest cell dimension; Z/2 only; no representatives.

The operations must describe a zigzag of cell complexes: every face of an inserted cell is in the complex at that moment and has one dimension less; a vertex has no face, an edge two; the faces of a cell of dimension 2 or more form a cycle; a cell is not inserted while it is in the complex, nor removed while it is not or while a coface of it is. When the operations have values, the values must be monotone (all non-decreasing or all non-increasing) and not NaN; either every operation has a value or none has.

**Parameters**

- `ops`: A sequence of `insert_op` and `remove_op` operations, or a `PackedZigzag`.
- `min_persistence`: Leave out the finite bars with `death - birth <= min_persistence`, in the units the bars are reported in: on the values when every operation has one (`index_pairs` then keeps every bar), otherwise in operations (a bar is at least one operation long, so 1 leaves out the bars that last one operation). A finite number `>= 0`.

**Returns**

- `ZigzagPersistence`: `index_pairs`, and `pairs` when every operation has a value: on non-increasing values the two endpoints are swapped so that birth <= death, and a bar between two operations of one value is left out.

**Raises**

- `TypeError`: An entry that is not an operation.
- `ValueError`: Operations that do not describe a zigzag of cell complexes (the message names the operation), values that are not monotone, or a value missing from some operations only.
- `MemoryError`: Over 26,843,545 operation objects: their packed copy would pass the 1 GiB conversion budget; pass a `PackedZigzag`.

### `insert_op`

```py
def insert_op(
    cell: int,
    boundary: Sequence[int],
    dim: int,
    value: Optional[float] = None,
) -> InsertOp
```

Insert cell `cell` of dimension `dim` with faces `boundary` (the ids of its faces one dimension down, empty for a vertex), at `value` if given.

### `remove_op`

```py
def remove_op(cell: int, value: Optional[float] = None) -> RemoveOp
```

Remove cell `cell`, at `value` if given.

### `vineyard`

```py
def vineyard(
    complex: Any,
    frames: Sequence[Any],
    *,
    coeff: int = 2,
    min_persistence: float = 0,
    representatives: Optional[Mapping[str, Any]] = None,
) -> Vineyard
```

The persistence vineyard of a filtered simplicial complex whose values change, by the transposition updates of [@cohen-steiner-edelsbrunner-and-morozov-2006].

`complex.filtrations` are the values at time 0, and `frames[m]` (one value per simplex, in the complex's order) those at time `m + 1`. Between two frames every value moves on a straight line, and the result follows every class of the persistence diagram through that homotopy over Z/`coeff`. The matrix decomposition behind `persistence` is computed once, at time 0, and repaired in time linear in the number of simplices each time two simplices adjacent in the filtration order exchange their places.

The complex must be closed, and monotone at time 0 and at every frame; every value must be finite. Simplices of equal value keep their order, which at time 0 is the documented order of a `Complex`: at a frame the vines' points with `death > birth` are the pairs of `persistence` of the complex with that frame's values. Memory bounds a vineyard before its size limits do: the decomposition keeps U and every column addition of the reduction at time 0, and transpositions fill it in further.

**Parameters**

- `complex`: The complex at time 0, as `persistence` takes it.
- `frames`: The values at times 1, 2, …: a sequence of arrays, one value per simplex each (a 2-D array is a sequence of its rows).
- `coeff`: The prime `p` of the coefficient field Z/p, from 2 to 2^31 − 1.
- `min_persistence`: Leave out the vines whose `death - birth` is at most `min_persistence` at every knot; essential vines are always kept.
- `representatives`: A dict: `times`, the times at which to extract representative cycles, each a finite number in `[0, number of frames - 1]`, in the order returned; `dims`, the homology dimensions (default every dimension present; `[]` returns none). One representative cycle per kept vine persisting at each requested time (`death > birth` at that time, or essential). Every transposition with crossing time `<= t` is applied before the snapshot at `t` is taken.

**Returns**

- `Vineyard`: The vines by dimension, and within a dimension in the order of `persistence(complex)` at time 0.

**Raises**

- `ValueError`: A complex that is not closed or not monotone at some frame, a value that is not finite, a frame of the wrong length, or an option out of range; the message names the simplex or option.

### `cubical_vineyard`

```py
def cubical_vineyard(
    images: Sequence[Any],
    *,
    coeff: int = 2,
    min_persistence: float = 0,
    representatives: Optional[Mapping[str, Any]] = None,
) -> CubicalVineyard
```

The persistence vineyard of a sequence of images or volumes of one shape, following the classes of the sublevel-set diagram (T-construction, as `cubical_persistence`) across frames over Z/`coeff`.

Each image assigns values to the cells of one shared cubical complex: each top-dimensional cell takes its own value, each lower cell the minimum among the top cells containing it. Between consecutive images each cell's value moves linearly, and the vines follow that homotopy by the transposition updates of `vineyard`. At image `m` the vine points with `death > birth` are the pairs of `cubical_persistence(images[m], coeff=coeff)`. Cell values are interpolated rather than pixel values: a lower cell takes the linear interpolation of its two cell values, which can lie below the T-construction value of the interpolated image.

**Parameters**

- `images`: The images, arrays of one shape with finite values (a 3-D array is a sequence of 2-D images).
- `coeff`: The prime `p` of the coefficient field Z/p, from 2 to 2^31 − 1.
- `min_persistence`: As `vineyard`.
- `representatives`: A dict: `times`, the times at which to extract representative cycles, each a finite number in `[0, number of frames - 1]`, in the order returned; `dims`, the homology dimensions (default every dimension present; `[]` returns none). One representative cycle per kept vine persisting at each requested time (`death > birth` at that time, or essential). Every transposition with crossing time `<= t` is applied before the snapshot at `t` is taken.

**Returns**

- `CubicalVineyard`: Cells are bitmap positions, numbered as in `CubicalComplex`.

**Raises**

- `ValueError`: No image, images of different shapes, a value that is not finite, or an option out of range.

### `rips_vineyard`

```py
def rips_vineyard(
    clouds: Sequence[Any],
    *,
    max_dim: int = 1,
    max_edge_length: float = inf,
    coeff: int = 2,
    min_persistence: float = 0,
    representatives: Optional[Mapping[str, Any]] = None,
) -> RipsVineyard
```

The persistence vineyard of a moving point cloud, following the classes of the Vietoris–Rips diagram across frames over Z/`coeff`.

`clouds[m]` holds the same points in the same order at time `m`. One shared complex serves all clouds: every simplex up to dimension `max_dim + 1` whose edges each have length at most `max_edge_length` in at least one cloud. Cloud `m` assigns each simplex the length of its longest edge there, as `rips_complex` does, and between consecutive clouds each simplex's value moves linearly; the vines follow that homotopy by the transposition updates of `vineyard`. At cloud `m` the vine points with `death > birth` are the pairs of `rips_persistence(clouds[m], max_dim=max_dim, coeff=coeff)`. With a finite `max_edge_length` every vine is exact while `death` is below `max_edge_length`; a death at or above it says only that the class persists until at least `max_edge_length`.

**Parameters**

- `clouds`: The point clouds, each with the `n` points of `d` coordinates of `clouds[0]`, finite (a 3-D array is a sequence of `(n, d)` clouds).
- `max_dim`: The highest homology dimension, an integer from 0 to 9.
- `max_edge_length`: Keep only the simplices whose edges each have length at most this in at least one cloud, non-negative. Default `inf`: every simplex up to dimension `max_dim + 1`, so every vine is exact.
- `coeff`: The prime `p` of the coefficient field Z/p, from 2 to 2^31 − 1.
- `min_persistence`: As `vineyard`.
- `representatives`: A dict: `times`, the times at which to extract representative cycles, each a finite number in `[0, number of frames - 1]`, in the order returned; `dims`, the homology dimensions (default every dimension present; `[]` returns none). One representative cycle per kept vine persisting at each requested time (`death > birth` at that time, or essential). Every transposition with crossing time `<= t` is applied before the snapshot at `t` is taken.

**Returns**

- `RipsVineyard`: The vines and the shared complex they index.

**Raises**

- `ValueError`: No cloud, clouds of different sizes, non-finite coordinates, two points whose squared distance overflows, or an option out of range.

### `volume_optimal_cycles`

```py
def volume_optimal_cycles(
    complex: Any,
    *,
    dim: int,
    pair: Optional[tuple[float, float]] = None,
    min_persistence: float = 0,
) -> VolumeOptimalCycles
```

Experimental: volume-optimal cycles in dimension `dim`, by the merge-tree / Alexander-duality method of [@obayashi-2018], §5.

Meaningful for triangulations of convex domains in R^(dim + 1), such as alpha complexes. With `pair`, the cycle of that one finite pair (or the pair echoed with `found[0] == 0`); without, every finite pair's (longer than `min_persistence`), sorted by birth then death. The engine orders and checks the complex itself (closed, values non-decreasing from face to coface; a simplex's vertices in any order, none listed twice). The general L1 problem and stable volumes are not implemented.

**Parameters**

- `complex`: The complex, as `persistence` takes it.
- `dim`: The homology dimension `n - 1` of a triangulation of a convex domain in Rⁿ, a non-negative integer.
- `pair`: One finite pair `(birth, death)`: find its cycle only.
- `min_persistence`: Without `pair`, leave out the pairs with `death - birth <= min_persistence` and their cycles.

**Returns**

- `VolumeOptimalCycles`

**Raises**

- `ValueError`: A complex the engine refuses, an empty complex with `pair`, or an option out of range.

## Reading diagrams

Functions of one diagram, or of one homology dimension's pairs (`D.pairs[k]`), and the distances between two diagrams of one dimension.

### `betti_numbers`

```py
def betti_numbers(diagram: Any, t: float) -> np.ndarray
```

The Betti numbers at `t`, read off the diagram.

Entry `k` is the number of pairs of Hₖ with `birth <= t < death`, an essential class (death `inf`) counted at every `t >= birth`, `t = inf` included: the rank of Hₖ of the complex of the simplices valued `<= t`. One entry per dimension of the diagram. Computed by the Rust core, by binary search in each dimension's sorted births and finite deaths.

**Parameters**

- `diagram`: A `Diagram` (or any object with `pairs`, one `(n, 2)` or flat array per dimension).
- `t`: The value, not NaN.

**Returns**

- `numpy.ndarray`: uint32, one entry per dimension.

**Raises**

- `ValueError`: A pair with `birth > death` or NaN, or `t` NaN.

### `betti_curve`

```py
def betti_curve(diagram: Any, grid: Any) -> np.ndarray
```

The Betti curves on `grid` (any order, no NaN): `curves[k, i]` is `betti_numbers(diagram, grid[i])[k]`, by the Rust core.

**Parameters**

- `diagram`: As `betti_numbers`.
- `grid`: The points at which to evaluate, no NaN.

**Returns**

- `numpy.ndarray`: uint32 of shape `(dimensions, len(grid))`.

**Raises**

- `ValueError`: As `betti_numbers`, or a NaN in `grid`.

### `persistence_landscape`

```py
def persistence_landscape(pairs: Any, *, grid: Any, layers: int = 1) -> np.ndarray
```

The persistence landscape of one dimension's pairs.

`λ_k(t)` is the k-th largest of `max(0, min(t - birth, death - t))` over the finite pairs, counted with multiplicity (0 when fewer than k pairs hold `t` strictly inside). Essential pairs carry no tent. Each value is one tent evaluated as `min(t - birth, death - t)` by the Rust core, so the result does not depend on how the work is ordered.

**Parameters**

- `pairs`: One dimension's pairs, an `(n, 2)` array (or flat): finite births, deaths at least the birth or `inf`.
- `grid`: The points at which to evaluate, finite, any order.
- `layers`: How many landscape functions, a positive integer (`layers * len(grid)` at most 2^27).

**Returns**

- `numpy.ndarray`: float64 of shape `(layers, len(grid))`: `landscape[k - 1, i] = λ_k(grid[i])`.

**Raises**

- `ValueError`: A pair this function does not read, a grid point that is not finite, or too many values.

### `persistence_image`

```py
def persistence_image(
    pairs: Any,
    *,
    resolution: Union[int, tuple[int, int]],
    bounds: Union[Literal['auto'], ImageBounds, Mapping[str, float]] = 'auto',
    sigma: float = 0.1,
    weight_power: float = 1,
) -> PersistenceImage
```

The persistence image of one dimension's pairs [@adams-et-al-2017].

Each finite pair with `death > birth` adds `persistence ** weight_power` times the Gaussian `exp(-((x - birth)² + (y - persistence)²) / (2 sigma²))`, evaluated at the pixel centres by the Rust core (each pixel's terms added in the order of the pairs). The Gaussian is not normalised: [@adams-et-al-2017] and GUDHI's `PersistenceImage` divide it by `2π sigma²`, so their values are these times `1 / (2π sigma²)`. The result's `values` can be fed to `cubical_persistence`.

**Parameters**

- `pairs`: One dimension's pairs, as `persistence_landscape` reads them.
- `resolution`: Pixels: `n` for `n × n`, or `(rows, columns)` (rows along persistence, columns along birth); at most 2^27 pixels.
- `bounds`: The region covered, an `ImageBounds` (or a mapping with its fields), or `'auto'`: the finite pairs' births and persistences padded by 10 %, persistence from 0.
- `sigma`: The standard deviation of the Gaussian at each pair, positive and finite.
- `weight_power`: A pair weighs `persistence ** weight_power`, finite.

**Returns**

- `PersistenceImage`: `values` of shape `(rows, columns)`, and the bounds used.

**Raises**

- `ValueError`: A pair this function does not read, `'auto'` bounds without a finite pair, bounds that are empty or not finite, or an option out of range.

### `diagram_wasserstein`

```py
def diagram_wasserstein(D: Any, E: Any, *, order: float, internal_p: float = inf) -> DiagramMatching
```

The exact Wasserstein distance of order `order` between two persistence diagrams of one homology dimension, with an optimal matching.

Essential points (`death = inf`, `birth = -inf`, or both) are matched among their own kind by their finite coordinate; differing counts of a kind give `inf` (as GUDHI and Hera [@kerber-morozov-and-nigmetov-2017]). Distances between points and to the diagonal are computed without overflow or underflow wherever they are representable. The distance is returned only when the powers it is summed from are: a distance to the power `order` that overflows, or a sum of powers below 2⁻⁹⁴⁰ while the diagrams differ, is refused. As `W_q(kD, kE) = k W_q(D, E)`, scaling the diagrams (down for an overflow, up for an underflow) or a lower `order` brings the powers into range. Dense finite-point costs are limited to 16,777,216 entries (128 MiB, about 4,096 finite points per side); a larger request is refused before allocation (use fewer points, or `diagram_bottleneck`, which builds no matrix).

**Parameters**

- `D`, `E`: The diagrams, `(n, 2)` arrays of `(birth, death)` (or flat).
- `order`: The Wasserstein order q, finite and `>= 1`. Required: GUDHI defaults to 1, Dionysus and giotto-tda to 2.
- `internal_p`: The ground metric `L_p` between points, `>= 1` or `inf` (GUDHI's default).

**Returns**

- `DiagramMatching`: `distance`, and `matching` as `(m, 2)` int32 rows `(i, j)`, `-1` for the diagonal; empty when `distance` is `inf`.

**Raises**

- `ValueError`: An odd length, a NaN, a point that is not a pair, `order` or `internal_p` out of range, a power out of range, or too many finite points (the message starts with `input too large:`).

### `diagram_bottleneck`

```py
def diagram_bottleneck(D: Any, E: Any) -> DiagramMatching
```

The exact bottleneck distance (L∞ ground metric) between two persistence diagrams of one homology dimension, with an optimal matching.

Essential points are matched as by `diagram_wasserstein`, and differing counts give `inf`. Distances between finite points and to the diagonal never overflow; a finite distance that a double cannot hold (matched essential points about 1e308 apart) is refused, as by `diagram_wasserstein`.

**Parameters**

- `D`, `E`: The diagrams, `(n, 2)` arrays of `(birth, death)` (or flat).

**Returns**

- `DiagramMatching`

**Raises**

- `ValueError`: An odd length, a NaN, a point that is not a pair, or a distance a double cannot hold.

## Two-parameter persistence

Persistent homology over two parameters at once, over Z/2. A module is carried by its minimal presentation (`Presentation`): `function_rips_presentation`, `degree_rips_presentation`, `bifiltration_presentation` and `firep_presentation` compute one; `bigraded_betti` and `fibered_barcode` read it, and `coarsen_presentation` coarsens it onto a grid as RIVET does. `parse_rivet_input` reads a RIVET input file and `rivet_presentation` computes its module. The augmented arrangement, for many barcodes along lines, is `augmented_arrangement` in `topolab_tda.experimental`.

### `function_rips_presentation`

```py
def function_rips_presentation(
    points: Any,
    values: Any,
    *,
    degree: int = 1,
    max_edge_length: float = inf,
) -> Presentation
```

The minimal presentation of the degree-`degree` homology of the function-Rips bifiltration of a point cloud or a distance matrix, over Z/2: the simplex on a set of points is present at `(a, r)` when every point has function value `<= a` and every pair is at distance `<= r`. `values[i]` is the function at point `i` (for instance a codensity, so that dense regions come first).

Degrees 0, 1 and 2 never build the complex (degrees 0 and 1 take thousands of points, degree 2 hundreds); higher degrees build it up to dimension `degree + 1`. The presentation is computed by the bigraded reduction of [@lesnick-and-wright-2022] with the column queue of [@kerber-and-rolle-2021].

**Parameters**

- `points`: A point cloud (an `(n, d)` array or a `PointCloud`) or a `DistanceMatrix`.
- `values`: One finite function value per point.
- `degree`: The homology degree, an integer from 0 to 254.
- `max_edge_length`: The largest edge kept, non-negative; `inf` keeps every pair.

**Returns**

- `Presentation`

**Raises**

- `TypeError`: An input that is neither a point cloud nor a distance matrix, or values that are not numbers.
- `ValueError`: Non-finite coordinates or values, a negative or NaN distance, not one value per point, an option out of range, or an input over a size limit (the message starts with `input too large:`).

### `degree_rips_presentation`

```py
def degree_rips_presentation(
    points: Any,
    *,
    degree: int = 1,
    max_edge_length: float = inf,
) -> Presentation
```

The minimal presentation of the degree-`degree` homology of the degree-Rips bifiltration of a point cloud or a distance matrix, over Z/2: at `(−k, r)`, the Rips complex at scale `r` on the points with at least `k` other points within `r`.

The first coordinate is minus the degree, so that the complex grows along both axes; it needs no function on the points. Every simplex has one grade per degree its points reach, so the cost grows with the number of simplices times the number of points: for small clouds (about 60 points in degree 1 take a second).

**Parameters**

- `points`: A point cloud (an `(n, d)` array or a `PointCloud`) or a `DistanceMatrix`.
- `degree`: The homology degree, an integer from 0 to 254.
- `max_edge_length`: The largest edge kept, non-negative; degrees are counted among the edges kept. `inf` keeps every pair.

**Returns**

- `Presentation`

**Raises**

- `TypeError`: An input that is neither a point cloud nor a distance matrix.
- `ValueError`: Non-finite coordinates, a negative or NaN distance, an option out of range, or an input over a size limit (the message starts with `input too large:`).

### `bifiltration_presentation`

```py
def bifiltration_presentation(bifiltration: Any, *, degree: int = 1) -> Presentation
```

The minimal presentation of the degree-`degree` homology of any bifiltered cell complex, one grade a cell or several, over Z/2.

Without `grade_offsets` every cell has one grade and every facet's grade must be at most its cell's in both coordinates; with it the bifiltration is multicritical, and a facet must be present wherever its cell is (see `Bifiltration`).

**Parameters**

- `bifiltration`: A `Bifiltration`, or a mapping with its fields: `dims` (integers from 0 to 255), `grades`, `offsets`, `facets` and optionally `grade_offsets`.
- `degree`: The homology degree, an integer from 0 to 254.

**Returns**

- `Presentation`

**Raises**

- `TypeError`: A bifiltration that is not a `Bifiltration` or a mapping, or a field that is not an array of numbers.
- `ValueError`: An index out of range, a grade that is not finite, offsets that do not frame the facets or the grades, a facet of the wrong dimension or present at fewer grades than its cell, a degree out of range, or an input over a size limit; the message names the cell.

### `bigraded_betti`

```py
def bigraded_betti(presentation: Any) -> BigradedBetti
```

The bigraded Betti numbers ξ₀, ξ₁, ξ₂ of a presented module (the grades of the generators, the relations and the relations among relations, with multiplicity) and its Hilbert function, the dimension of the module at every point of the plane, over Z/2.

**Parameters**

- `presentation`: A `Presentation`, or a mapping with its fields.

**Returns**

- `BigradedBetti`

**Raises**

- `TypeError`: A presentation that is not one or a mapping, or a field that is not an array of numbers.
- `ValueError`: A presentation the engine refuses: axes that are not finite and strictly increasing, a grade outside the axes, relations out of order, or a relation with a generator that does not exist, is listed out of order or has a larger grade.

### `fibered_barcode`

```py
def fibered_barcode(presentation: Any, lines: Lines) -> Union[FiberedBarcode, list[FiberedBarcode]]
```

The fibered barcode of a presented module: its barcode along each given line of non-negative slope, over Z/2. Restricted to such a line, a two-parameter module is a one-parameter module, and this is its barcode, in the line's parameter (each grade pushed to the first point of the line above it, as in [@lesnick-and-wright-2015]). One line gives one barcode; a list or tuple of lines a list of barcodes, in one call.

The engine builds each line as the Rust crate's `Line::new` (a direction, normalised) or `Line::from_angle` (an angle: 0, 45 and 90 degrees exactly, others from the cosine and sine of the `libm` crate, a port of musl's) builds it, so the barcodes and the lines returned are the npm package's and the Rust crate's, bit for bit.

**Parameters**

- `presentation`: A `Presentation`, or a mapping with its fields.
- `lines`: A `SliceLine` or a dict with `point` and `direction` or `angle`, or a list or tuple of them.

**Returns**

- `FiberedBarcode or list of FiberedBarcode`

**Raises**

- `TypeError`: A presentation or a line of the wrong type, or a point or a direction that is not two numbers.
- `ValueError`: A presentation the engine refuses (see `bigraded_betti`), a point that is not finite, a direction that is negative, not finite or zero, or an angle outside 0 to 90 degrees.

### `coarsen_presentation`

```py
def coarsen_presentation(
    presentation: Any,
    *,
    xbins: int = 0,
    ybins: int = 0,
    x_range: Union[tuple[float, float], Sequence[float], None] = None,
    y_range: Union[tuple[float, float], Sequence[float], None] = None,
) -> Presentation
```

The minimal presentation of the module coarsened onto a grid, as RIVET coarsens with `--xbins` and `--ybins`, over Z/2: `xbins` values evenly spaced over `x_range`, the last at its end (`lo + k (hi − lo) / xbins`, `k = 1 … xbins`), the same for `y`, and every grade rounded up to the grid. The coarsened module at a point is the module at the largest grid point below it, so fewer grades, fewer anchors and a smaller augmented arrangement, at the price of moving every interval's ends up to the grid.

**Parameters**

- `presentation`: A `Presentation`, or a mapping with its fields. Its `degree` is carried over (0 when it is not a number).
- `xbins`: Bins on the first axis, a non-negative integer. 0 keeps the axis as it is, and so does an axis with at most this many distinct grades.
- `ybins`: Bins on the second axis, as `xbins`.
- `x_range`: `(lo, hi)` covered by the bins of the first axis, finite with `lo <= hi`; `hi` must be at least the largest first coordinate of the grades. Default: from the smallest to the largest one.
- `y_range`: `(lo, hi)` covered by the bins of the second axis, as `x_range`.

**Returns**

- `Presentation`

**Raises**

- `TypeError`: A presentation of the wrong type, or a range that is not two numbers.
- `ValueError`: A presentation the engine refuses (see `bigraded_betti`), a range that is not finite, has `lo > hi` or ends below the largest grade, or a bin count out of range.

### `firep_presentation`

```py
def firep_presentation(firep: Any, *, degree: int = 1) -> Presentation
```

The minimal presentation of the homology of a chain complex of free bigraded modules `C2 → C1 → C0` at its middle (RIVET's FIRep input), over Z/2.

**Parameters**

- `firep`: A `Firep`, or a mapping with its fields `high`, `low` (each a `FirepMatrix` or a mapping) and `low_rank`.
- `degree`: The homology degree recorded in the result, an integer from 0 to 254 (the module is the homology at `C1` whatever it is).

**Returns**

- `Presentation`

**Raises**

- `TypeError`: A FIRep or a map that is not one or a mapping, or a field that is not an array of numbers or a number.
- `ValueError`: A row out of range or listed twice, a grade that is not finite, a row of `high` whose grade is above its column's, maps that do not compose to zero, offsets that do not frame the rows, or an option out of range.

### `parse_rivet_input`

```py
def parse_rivet_input(text: str) -> RivetInput
```

Read the text of a RIVET input data file into data, as `RivetInput`.

The six kinds of file of RIVET 1.1 are read: `points`, `points_fn`, `metric`, `metric_fn`, `bifiltration` (multicritical allowed) and `firep`; `--datatype` selects the kind, `points` when the flag is absent. A line that starts with `#` is a comment and a blank line is ignored. A line that starts with `--` is a flag, `--name value`, the value the rest of the line (`True` when there is none); a repeated flag keeps its last line. Where the documentation allows commas, numbers are separated by spaces or commas; the bifiltration and firep formats separate them by spaces only.

A distance matrix is read in either of the two forms the documentation gives (the full matrix, or the entries above the diagonal, line `i` holding the distances from point `i` to the points after it), and the upper-triangular one is expanded to the full symmetric matrix. A bifiltration keeps the file's simplex order, and every facet must itself be listed as a simplex, on any line of the file; with `--xreverse` (`--yreverse`) the x (y) coordinate of every grade is negated (a negated zero stays zero), so that the result is an increasing bifiltration. The grades of a firep are as the file gives them; a firep's reverse flags are kept in `flags` only.

The Rust crate reads the file (`parse_rivet_input`), as for the npm package's `parseRivetInput`: the rules and the messages are the same; whitespace is JavaScript's.

**Parameters**

- `text`: The text of the file.

**Returns**

- `RivetInput`

**Raises**

- `TypeError`: `text` not a str, or a file with a value of the wrong kind (a token that is not a number, a line without its semicolon, a flag without a name, `--datatype` or `--maxdist` without a value).
- `ValueError`: A wrong count, an index out of range, a number that is not finite, a repeated simplex, a missing facet or an unknown `--datatype`. Every message names the 1-based line the error is on.

### `rivet_presentation`

```py
def rivet_presentation(text: str, *, degree: int = 0) -> Presentation
```

The minimal presentation of the module the RIVET input file `text` describes, in degree `degree`, over Z/2, built as RIVET 1.1 builds it (by the Rust crate's `rivet_presentation`):

- A point cloud or a metric space with function values (`points_fn`, `metric_fn`) gives the function-Rips bifiltration (`function_rips_presentation`); `--xreverse` filters by decreasing value (the values negated), and `--bifil degree` gives the degree-Rips bifiltration instead.

- Without function values (`points`, `metric`) it is the degree-Rips bifiltration (`degree_rips_presentation`, whose first coordinate is minus the degree); `--bifil function` gives the function-Rips bifiltration of `balldensity[]`, by decreasing value.

- `--function balldensity[r]`, `gaussian[σ]` or `eccentricity[p]` computes the function on the points or the metric space (values in the file are not used) and gives its function-Rips bifiltration, whatever `--bifil` says: the ball density `C·#{y : d(x, y) <= r}`, the Gaussian density `C·Σ_y exp(−d(x, y)²/(2σ²))` (`C` makes the values sum to 1) and the eccentricity `(Σ_y d(x, y)^p / n)^(1/p)`. Empty brackets take RIVET's defaults: `r` and `σ` RIVET 1.1's 20th percentile of the distances (entry `⌊M/5⌋ − 1` of the distances of all `M` pairs in increasing order, coincident points' zeros counted; 0 when `M < 5`, and then a point's density counts the points that coincide with it), and `p = 1`. `p` may be any real number at least 1, as RIVET's documentation defines it (RIVET 1.1 truncates it to an integer). The filtration is by decreasing value, with or without `--xreverse`, as RIVET's documentation sets it.

- A bifiltration gives `bifiltration_presentation`, a FIRep `firep_presentation`.

Rips bifiltrations go up to `--maxdist`. The degree defaults to 0, as RIVET's `--homology` does, where the other presentation functions default to 1. To read the file's data, use `parse_rivet_input`.

**Parameters**

- `text`: The text of a RIVET input file.
- `degree`: The homology degree (RIVET's `--homology`), an integer from 0 to 254. Default 0, as in RIVET.

**Returns**

- `Presentation`

**Raises**

- `TypeError`: `text` not a str, or as `parse_rivet_input`.
- `ValueError`: As `parse_rivet_input` and the builder the file selects; `--function user` on a file without function values, a `--function` of another form, `--yreverse` on a Rips bifiltration, a negative `--maxdist` on one, a negative distance, or a degree out of range.

## Types

The results are frozen dataclasses of NumPy arrays, numbers and strings, with the npm package's fields in snake_case; the inputs that are not plain arrays are dataclasses too.

### `AlphaPersistence`

```py
class AlphaPersistence(BuilderPersistence):
    pairs: tuple[F64, ...]
    scale: Scale
    coeff: int
    complex: Optional[Complex] = None
    flattened: Optional[Flattened] = None
```

The result of `alpha_persistence`; `flattened` is set only when `flat_tolerance` flattened the input.

### `Bifiltration`

```py
class Bifiltration:
    dims: U8
    grades: F64
    offsets: U32
    facets: U32
    grade_offsets: Optional[U32] = None
```

A bifiltered cell complex: cell `k` has dimension `dims[k]` and the facets `facets[offsets[k]:offsets[k + 1]]` (cell indices; none for a vertex). Without `grade_offsets` each cell has one grade, row `k` of `grades`, and every facet's grade must be at most its cell's in both coordinates. With `grade_offsets` the bifiltration is multicritical: cell `k` is present from each of the grades in rows `grade_offsets[k]:grade_offsets[k + 1]` of `grades` on, and a facet must be present wherever its cell is. A mapping with these fields is read the same way.

### `BigradedBetti`

```py
class BigradedBetti:
    b0: F64
    b1: F64
    b2: F64
    xs: F64
    ys: F64
    hilbert: U32
```

The bigraded Betti numbers of a module and its Hilbert function. `b0`, `b1` and `b2` are `(k, 2)` arrays of grades, one row per generator (ξ₀), relation (ξ₁) and relation among the relations (ξ₂), with multiplicity. `hilbert[iy, ix]` is the dimension of the module at `(xs[ix], ys[iy])` and at every point up to the next grid line on either axis; the module is zero below `xs[0]` or `ys[0]`.

### `BoxExtent`

```py
class BoxExtent:
    lower: F64
    upper: F64
```

A box: its lower and its upper corner.

### `BoxFiltration`

```py
class BoxFiltration(Complex):
    vertices: I32
    offsets: U32
    filtrations: F64
    scale: Scale = 'value'
    num_steps: int
    step_size: float
    growth: float
    max_birth_step: int
    num_edges: int
    diagnostics: BoxFiltrationDiagnostics
    boxes: Optional[tuple[tuple[BoxExtent, ...], ...]] = None
```

The box filtration: the complex, the grid of values `{0, step_size, …, num_steps * step_size}`, the diagnostics and, with `boxes=True`, `boxes[step][i]`, box `i` at value `step * step_size`.

### `BoxFiltrationDiagnostics`

```py
class BoxFiltrationDiagnostics:
    expansions: int
    descent_steps: int
    iteration_cap_hits: int
```

Numerical diagnostics of the box filtration's growth engine. `iteration_cap_hits` must be 0.

### `BuilderPersistence`

```py
class BuilderPersistence(Diagram):
    pairs: tuple[F64, ...]
    scale: Scale
    coeff: int
    complex: Optional[Complex] = None
```

The diagram of a builder's `…_persistence` function, and with `complex=True` the complex it was computed from.

### `Complex`

```py
class Complex:
    vertices: I32
    offsets: U32
    filtrations: F64
    scale: Scale = 'value'
```

A filtered simplicial complex as three arrays (CSR): simplex `i` is `vertices[offsets[i]:offsets[i + 1]]`, its vertex ids increasing, entered at `filtrations[i]`.

Every builder lists its simplices by value (`-0` equal to `+0`), then by dimension, then lexicographically on the increasing vertex lists. Values never decrease, and every face comes before its cofaces. A function that takes a complex accepts each simplex's vertices in any order and any object with these three fields (a mapping included).

### `CubicalComplex`

```py
class CubicalComplex:
    shape: tuple[int, ...]
    cells: U32
    dims: U8
    filtrations: F64
    scale: Literal['value'] = 'value'
```

Every cell of a T-construction cubical complex, in the order (value, cell dimension, bitmap position). `cells[i]` is a position in the bitmap, the grid of `2 * shape[a] + 1` positions along axis `a`, numbered row-major: a cell's coordinate is odd along the axes it spans, and the pixel `(p0, p1, …)` is the cell `(2 p0 + 1, 2 p1 + 1, …)`.

### `CubicalVineyard`

```py
class CubicalVineyard:
    dims: U8
    offsets: U32
    times: F64
    births: F64
    deaths: F64
    birth_cells: U32
    death_cells: I32
    transpositions: int
    switches: int
    shape: tuple[int, ...]
    coeff: int
    scale: Literal['value'] = 'value'
    representatives: Optional[VineyardRepresentatives] = None
```

The vineyard of a sequence of images: the fields of `Vineyard` with bitmap positions (`birth_cells`, `death_cells`) in place of simplex indices, and the images' common `shape`.

### `Diagram`

```py
class Diagram:
    pairs: tuple[F64, ...]
    scale: Scale
    coeff: int
```

A persistence diagram: `pairs[k]` is an `(n, 2)` array of the `(birth, death)` pairs of Hₖ, `death = inf` for a class that persists at the end of the filtration, one array per homology dimension from 0 to the highest the call computes (empty ones included). Pairs of length zero are left out, and with `min_persistence` every finite pair with `death - birth <= min_persistence`.

### `DiagramMatching`

```py
class DiagramMatching:
    distance: float
    matching: I32
```

A distance between two diagrams and an optimal matching: row `(i, j)` of `matching` matches point `i` of `D` with point `j` of `E`, `-1` for the diagonal. `distance` is `inf` (and `matching` empty) when the essential parts cannot be matched.

### `DistanceMatrix`

```py
class DistanceMatrix:
    distances: F64
```

A dense `n × n` distance matrix: `distances` holds an `(n, n)` array or its `n²` entries row-major. Only the strict lower triangle (row `i`, column `j < i`) is read; no entry may be NaN or negative (`inf` is an absent edge).

Only a `DistanceMatrix` is read as a matrix: a bare `(n, n)` array passed to `rips_persistence` or `rips_complex` is a point cloud of `n` points in `n` dimensions. Wrap it: `rips_persistence(DistanceMatrix(distances=d))`.

### `EllipsoidGeometry`

```py
class EllipsoidGeometry:
    center: F64
    frame: F64
    semi_axes: F64
```

The ellipsoid fitted at one point: at value `f` of `ellipsoid_rips_complex` its semi-axes are `(f / 2) * semi_axes` along the rows of `frame`, at value `r` of `ellipsoid_cech_complex` `r * semi_axes`.

### `FiberedBarcode`

```py
class FiberedBarcode:
    pairs: F64
    point: tuple[float, float]
    direction: tuple[float, float]
```

The barcode of a module along one line. `pairs` is an `(n, 2)` array of `(birth, death)` in the line's parameter `t`, the point of the line at `t` being `point + t * direction`; `death` is `inf` for a class that persists along the rest of the line. Sorted by birth, then death. `direction` is a unit vector.

### `Firep`

```py
class Firep:
    high: FirepMatrix
    low: FirepMatrix
    low_rank: int
```

A chain complex of free bigraded modules `C2 → C1 → C0` over Z/2, RIVET's free implicit representation (FIRep): the module it presents is the homology at `C1`. `high` is `C2 → C1`, a column per generator of `C2`; `low` is `C1 → C0`, a column per generator of `C1` (its grades are those of `C1`); `low_rank` is the number of generators of `C0`. Every row of a column of `high` must have a grade at most the column's, and the two maps must compose to zero. A mapping with these fields is read the same way.

### `FirepMatrix`

```py
class FirepMatrix:
    grades: F64
    offsets: U32
    rows: U32
```

One map of a `Firep`: a column per generator of its source, with that generator's grade (row `j` of `grades`, an `(n, 2)` array or flat) and its non-zero rows `rows[offsets[j]:offsets[j + 1]]`, indices into the target's generators from 0. A mapping with these fields is read the same way.

### `FlattenableComplex`

```py
class FlattenableComplex(Complex):
    vertices: I32
    offsets: U32
    filtrations: F64
    scale: Scale = 'value'
    flattened: Optional[Flattened] = None
```

The complex of `alpha_complex` or `delaunay_cech_complex`; `flattened` is set only when `flat_tolerance` flattened the input.

### `Flattened`

```py
class Flattened:
    rank: int
    max_distance: float
```

What `flat_tolerance` did to a cloud: it was projected onto its least-squares line (`rank` 1) or plane (`rank` 2), and no point moved farther than `max_distance`.

### `ImageBounds`

```py
class ImageBounds:
    birth_min: float
    birth_max: float
    pers_min: float
    pers_max: float
```

The region of the (birth, persistence) plane a persistence image covers.

### `InsertOp`

```py
class InsertOp:
    cell: int
    boundary: tuple[int, ...]
    dim: int
    value: Optional[float] = None
```

An insertion of a cell into a zigzag (`insert_op`).

- `type` (property):

### `KFoldCoverComplex`

```py
class KFoldCoverComplex(Complex):
    vertices: I32
    offsets: U32
    filtrations: F64
    scale: Scale = 'value'
    mosaic_vertices: tuple[tuple[int, ...], ...]
    diagnostics: KFoldCoverDiagnostics
```

The k-fold cover complex; vertex `i` stands for the sorted k-subset `mosaic_vertices[i]` of the input points.

### `KFoldCoverDiagnostics`

```py
class KFoldCoverDiagnostics:
    mosaic_cells: int
    octahedra: int
    top_rhomboids: int
    clamped_cells: int
    exact_sign_fallbacks: int
    interval_anomalies: int
    used_exact_fallback: bool
    squared_radius_bound: float
```

Numerical diagnostics of the k-fold cover builder. `interval_anomalies` must be 0.

### `PackedZigzag`

```py
class PackedZigzag:
    records: F64
    with_values: bool = False
```

Zigzag operations without one object per operation: each record is `[kind, cell, dim, value, boundary_length, *boundary]`, `kind` 0 for an insertion and 1 for a removal (removals have dim 0 and no boundary). `with_values`: the value column holds the operations' values.

### `PersistenceImage`

```py
class PersistenceImage:
    values: F64
    shape: tuple[int, int]
    bounds: ImageBounds
```

A persistence image: `values[r, c]`, row `r` at persistence `pers_min + (r + 1/2) (pers_max - pers_min) / rows` (row 0 the lowest), column `c` at birth `birth_min + (c + 1/2) (birth_max - birth_min) / columns`.

### `PointCloud`

```py
class PointCloud:
    coords: F64
    d: int
```

`n` points of `d` coordinates, row-major: `coords[i * d + c]`.

Every function that takes a point cloud also takes an `(n, d)` array, read as `PointCloud(coords=array.reshape(-1), d=array.shape[1])`.

- `array` (property): The points as an `(n, d)` array (a view of `coords`).

### `Presentation`

```py
class Presentation:
    xs: F64
    ys: F64
    generators: U32
    relations: U32
    offsets: U32
    rows: U32
    degree: int
```

A minimal presentation of a two-parameter persistence module over Z/2: generators and relations with grades `(x, y)`, and each relation as a sum of generators. Grades are stored as indices into the axes: generator `i` has the grade `(xs[generators[i, 0]], ys[generators[i, 1]])`, and so has relation `j` with `relations`. Relation `j` is the sum of the generators `rows[offsets[j]:offsets[j + 1]]`, increasing within a relation; relations are ordered by `y`, then `x`. A function that takes a presentation also takes a mapping with these fields, `generators` and `relations` as `(n, 2)` arrays or flat.

### `RemoveOp`

```py
class RemoveOp:
    cell: int
    value: Optional[float] = None
```

A removal of a cell from a zigzag (`remove_op`).

- `type` (property):

### `RipsPersistence`

```py
class RipsPersistence(Diagram):
    pairs: tuple[F64, ...]
    scale: Scale
    coeff: int
    representatives: Optional[RipsRepresentatives] = None
```

A Rips diagram, with the representatives when asked for.

### `RipsRepresentative`

```py
class RipsRepresentative:
    dim: int
    pair_index: int
    birth: float
    death: float
    simplices: tuple[tuple[int, ...], ...]
    coefficients: tuple[int, ...]
    vertices: tuple[int, ...]
```

One representative as an object (`materialize`).

### `RipsRepresentatives`

```py
class RipsRepresentatives:
    kind: Literal['cycles', 'cocycles']
    dims: U8
    pair_index: U32
    births: F64
    deaths: F64
    simplex_offsets: U32
    vertex_offsets: U32
    vertices: I32
    coefficients: I32
```

The representatives of the pairs of a Rips diagram. Representative `i` stands for pair `pair_index[i]` of dimension `dims[i]`; its simplices are `simplex_offsets[i]:simplex_offsets[i + 1]`, their coefficients at the same positions of `coefficients` and their vertex ids, `dims[i] + 1` per simplex, ascending, in `vertices[vertex_offsets[i]:vertex_offsets[i + 1]]`.

### `RipsVineyard`

```py
class RipsVineyard(Vineyard):
    dims: U8
    offsets: U32
    times: F64
    births: F64
    deaths: F64
    birth_simplices: U32
    death_simplices: I32
    transpositions: int
    switches: int
    scale: Scale
    coeff: int
    representatives: Optional[VineyardRepresentatives] = None
    complex: Complex
```

The vineyard of a moving point cloud and its shared complex, valued as in `clouds[0]`, which `birth_simplices` and `death_simplices` index.

### `RivetInput`

```py
class RivetInput:
    datatype: RivetDatatype
    flags: dict[str, Union[str, bool]]
    max_distance: float
    points: Optional[PointCloud] = None
    distances: Optional[DistanceMatrix] = None
    values: Optional[F64] = None
    bifiltration: Optional[Bifiltration] = None
    firep: Optional[Firep] = None
```

One RIVET input data file as data (`parse_rivet_input`). The kind of file decides which fields are set: `points` for `'points'` and `'points_fn'`, `distances` (the full `n × n` matrix) for `'metric'` and `'metric_fn'`, `values` (one function value per point) for `'points_fn'` and `'metric_fn'`, and `bifiltration` or `firep` for those kinds. `flags` holds every flag of the file, `--name value` as `name` → `'value'` and a flag without a value as `True`; `max_distance` is `--maxdist` as a number, `inf` when the flag is absent. It is data to read: `rivet_presentation` takes the text of the file.

### `Scale`

```py
Scale = Literal["edge_length", "radius", "squared_radius", "squared_relaxation", "epsilon", "growth_radius", "value"]
```

The quantity a filtration's values measure, carried by every complex and diagram: `'edge_length'` (an edge length, twice a ball radius: Rips, ellipsoid Rips), `'radius'` (Čech, Delaunay–Čech, ellipsoid Čech), `'squared_radius'` (alpha, coupled alpha, k-fold cover; negative at weighted vertices), `'squared_relaxation'` (witness), `'epsilon'` (wing), `'growth_radius'` (box filtration), `'value'` (the caller's own values: cubical complexes, a complex the caller builds, zigzags).

### `Simplex`

```py
class Simplex:
    vertices: tuple[int, ...]
    filtration: float
```

One simplex: what `materialize` builds from a complex.

### `SliceLine`

```py
class SliceLine:
    point: tuple[float, float]
    direction: Optional[tuple[float, float]] = None
    angle: Optional[float] = None
```

A line of non-negative slope: through `point` along `direction` (both coordinates non-negative, not both zero), or, when `direction` is `None`, at `angle` degrees from the first axis (0 to 90). A dict with the keys `point` and `direction` or `angle` is read the same way.

### `Vineyard`

```py
class Vineyard:
    dims: U8
    offsets: U32
    times: F64
    births: F64
    deaths: F64
    birth_simplices: U32
    death_simplices: I32
    transpositions: int
    switches: int
    scale: Scale
    coeff: int
    representatives: Optional[VineyardRepresentatives] = None
```

The vines of a homotopy: vine `v` owns the knots `offsets[v]:offsets[v + 1]` of `times`, `births`, `deaths`, `birth_simplices` and `death_simplices` (`-1` for an essential class), in time order.

### `VineyardRepresentatives`

```py
class VineyardRepresentatives:
    times: F64
    vines: U32
    dims: U8
    births: F64
    deaths: F64
    offsets: U32
    cells: U32
    coefficients: I32
```

Representative cycles of a vineyard at requested times: `r` stands for vine `vines[r]` at time `times[r]`; its cycle is `cells[offsets[r]:offsets[r + 1]]` with the coefficients at the same positions, in `(-coeff/2, coeff/2]`.

### `VolumeOptimalCycle`

```py
class VolumeOptimalCycle:
    dim: int
    birth: float
    death: float
    cycle_vertices: tuple[int, ...]
    cycle_simplices: tuple[tuple[int, ...], ...]
    volume_simplices: tuple[tuple[int, ...], ...]
    found: bool
```

One volume-optimal cycle as an object (`materialize`).

### `VolumeOptimalCycles`

```py
class VolumeOptimalCycles:
    dim: int
    births: F64
    deaths: F64
    found: U8
    volume_offsets: U32
    volume_vertices: I32
    boundary_offsets: U32
    boundary_vertices: I32
    cycle_vertex_offsets: U32
    cycle_vertices: I32
```

Volume-optimal cycles. Result `r` is the pair `(births[r], deaths[r])` in dimension `dim`; its volume is the `(dim + 1)`- simplices in rows `volume_offsets[r]:volume_offsets[r + 1]` of `volume_vertices` (an `(rows, dim + 2)` array), its boundary the `dim`-simplices in rows `boundary_offsets[r]:boundary_offsets[r + 1]` of `boundary_vertices` (`(rows, dim + 1)`), and the cycle's distinct vertices `cycle_vertices[cycle_vertex_offsets[r]: cycle_vertex_offsets[r + 1]]`. `found[r]` is 0 when the merge tree has no answer for the pair.

### `WingGeometry`

```py
class WingGeometry:
    point: F64
    normal: F64
    normal_source: WingNormalSource
    curvature_radius: float
    neighborhood_scale: float
    outline: F64
```

One wing of the wing complex. `outline` holds the six offsets from `point` (A, B, C, D, C′, B′) at unit scale: at scale ε vertex `v` is `point + ε * outline[v]`.

### `WingNormalSource`

```py
WingNormalSource = Literal["supplied", "osculating", "tangent", "isolated"]
```

Where the normal of a wing (`WingGeometry.normal_source`) comes from.

### `ZigzagOp`

```py
ZigzagOp = Union[InsertOp, RemoveOp]
```

One operation of a zigzag, as `insert_op` and `remove_op` make them.

### `ZigzagPersistence`

```py
class ZigzagPersistence:
    index_pairs: tuple[F64, ...]
    pairs: Optional[tuple[F64, ...]] = None
    scale: Literal['value'] = 'value'
    coeff: Literal[2] = 2
```

The diagram of a zigzag. `index_pairs[k]`: the bars of Hₖ on operation indices, `(birth, death)`: the class exists after operation `birth` and no longer after operation `death`, `inf` when it persists after the last operation. `pairs[k]`, set when every operation has a value: the bars on those values.

## Ladder: Version

From `topolab_tda.ladder`, the twin of `@topolab/tda/ladder`.

### `version`

```py
def version() -> str
```

The version of the package and of its compiled module.

## Ladder: Ladder filtrations

### `rips_thinning_ladder`

```py
def rips_thinning_ladder(
    points: Any,
    *,
    keep: Sequence[Any],
    edge_lengths: Sequence[float],
    max_simplex_dim: int = 2,
) -> FlatLadderFiltration
```

The thinning model ([@hiraoka-nakashima-obayashi-and-xu-2023], §5.2) with Vietoris–Rips complexes.

The upper row is the Rips filtration of the cloud, the lower row the Rips filtration of the points kept, both at the given edge lengths. Rips of a subset is the full subcomplex of Rips of the whole cloud, so the rows nest.

**Parameters**

- `points`: A point cloud.
- `keep`: Whether each point survives the thinning (is in the lower row's cloud), one entry per point: `True` or `1` to keep it, `False` or `0`.
- `edge_lengths`: The edge lengths `ℓ_1 < … < ℓ_n`, finite, non-negative and strictly increasing: a simplex enters at the first `ℓ_i` at least its diameter.
- `max_simplex_dim`: The largest simplex dimension built (degree q needs q + 1), an integer from 0 to 8.

**Returns**

- `FlatLadderFiltration`

**Raises**

- `TypeError, ValueError`: Input the checks refuse.

### `flatten_ladder_filtration`

```py
def flatten_ladder_filtration(f: Any) -> FlatLadderFiltration
```

The flat form of a filtration (a `LadderFiltration`, a `FlatLadderFiltration` or a mapping with the same keys).

**Raises**

- `TypeError`: A filtration without its simplices, or an entry that is not a number.
- `ValueError`: An entry that is not an integer from 0 to 2^32 − 1, or `n` below 1.

### `interval_approximation`

```py
def interval_approximation(f: Any, *, dim: int, coeff: int = 2) -> IntervalApproximation
```

The source-sink interval approximation of the homology in degree `dim` of a ladder filtration, from `n(n+1)/2` zigzag persistence computations ([@hiraoka-nakashima-obayashi-and-xu-2023], Definition 3.25).

**Parameters**

- `f`: A ladder filtration.
- `dim`: The homology dimension q, an integer from 0 to 61.
- `coeff`: The prime p of the coefficient field GF(p), from 2 to 2^31 − 1.

**Returns**

- `IntervalApproximation`

**Raises**

- `TypeError, ValueError`: A filtration or option the checks or the engine refuse.

### `connected_persistence_diagram`

```py
def connected_persistence_diagram(
    a: IntervalApproximation,
    *,
    meta: Mapping[str, Any],
) -> dict[str, Any]
```

The connected persistence diagram ([@hiraoka-nakashima-obayashi-and-xu-2023], Definition 4.7) as a `topolab.cpd.v1` record: a dict with the record's own keys, ready for `json.dumps`.

Points carry exclusive deaths: the interval `[b, d]` of a row is the point `(b, d + 1)`, and a two-row interval `[b2,d2]_2 ⊔ [b1,d1]_1` is the coupling from `(b2, d2 + 1)` to `(b1, d1 + 1)`. Zero multiplicities are omitted; couplings may be negative.

**Parameters**

- `a`: What `interval_approximation` returns, on a ladder of length at least 2 (CL(1) has no diagram).
- `meta`: What the record says about its data: `title` and `provenance` (non-empty strings, required), `rows` (a mapping with keys `'1'` and `'2'`, each a non-empty string; a row left out keeps its default), `generator` (default: this function and the package version) and `synthetic` (`True` when the multiplicities were invented rather than computed from data; default `False`).

**Returns**

- `dict`: The `topolab.cpd.v1` record.

**Raises**

- `TypeError, ValueError`: An approximation or a meta field the checks refuse, an unknown meta key included.

### `interval_name`

```py
def interval_name(iv: Any) -> str
```

`[b,d]_1`, `[b,d]_2` or `[b2,d2]_2 ⊔ [b1,d1]_1`.

**Raises**

- `TypeError, ValueError`: A value that is not a `LadderInterval`.

### `decompose_cl4`

```py
def decompose_cl4(f: Any, *, dim: int, coeff: int = 2) -> CL4Decomposition
```

The exact indecomposable decomposition of the degree-`dim` homology over GF(p) of a ladder filtration on CL(n), `n <= 4` ([@hiraoka-nakashima-obayashi-and-xu-2023], §4.1).

76 zigzag persistence computations (one per course), then `d = A⁻¹ r` solved exactly. For `n < 4` the filtration is extended by zero into CL(4), every entry column shifted by `4 - n`, and the summands are mapped back to CL(n) by dropping those columns; extension by zero is fully faithful, so it preserves indecomposability and multiplicities. The engine refuses rather than return a non-integral or negative multiplicity.

**Parameters**

- `f`: A ladder filtration with `n <= 4`.
- `dim`: The homology dimension q, an integer from 0 to 61.
- `coeff`: The prime p of the coefficient field GF(p), from 2 to 2^31 − 1.

**Returns**

- `CL4Decomposition`

**Raises**

- `TypeError, ValueError`: A filtration or option the checks or the engine refuse, `n > 4` included.
- `RuntimeError`: An engine failure.

### `course_rank`

```py
def course_rank(f: Any, labels: Sequence[Sequence[int]], *, dim: int, coeff: int = 2) -> int
```

The course function ([@hiraoka-nakashima-obayashi-and-xu-2023], (4.1)) of the degree-`dim` homology: the multiplicity of the longest interval in the tour along an alternating zigzag course, labels as `(column, row)` (`F(1) → F(2) ← F(3) → …`). One zigzag computation.

**Raises**

- `TypeError, ValueError`: A filtration, label or option the checks or the engine refuse.

### `cl4_catalogue`

```py
def cl4_catalogue() -> CL4Catalogue
```

The 76 indecomposables of CL(4) (decomposition order) and the 76 courses of the course list.

### `cln_catalogue`

```py
def cln_catalogue(n: int) -> tuple[CLnIndecomposable, ...]
```

The indecomposables of CL(n), `n <= 4`, in the order of their extensions by zero in `cl4_catalogue`: 3, 11, 29 and 76 of them for n = 1…4.

**Raises**

- `ValueError`: `n` not an integer from 1 to 4.

## Ladder: Types

### `CL4Course`

```py
class CL4Course:
    id: str
    remark: str
    labels: tuple[tuple[int, int], ...]
```

One of the 76 alternating zigzag courses of the CL(4) course list: labels as `(column, row)`, alternating forward/backward from the first arrow.

### `CL4Decomposition`

```py
class CL4Decomposition:
    n: int
    dim: int
    coeff: int
    course_ranks: np.ndarray
    multiplicities: np.ndarray
    summands: tuple[Summand, ...]
    is_interval_decomposable: bool
```

The decomposition of the homology in degree `dim` of a ladder filtration on CL(n), `n <= 4`: the 76 course ranks and the 76 multiplicities on CL(4) (of the extension by zero when n < 4), and the summands with non-zero multiplicity placed on CL(n).

### `CL4Indecomposable`

```py
class CL4Indecomposable:
    name: str
    interval: Optional[LadderInterval]
    dimension_vector: tuple[int, ...]
```

One of the 76 indecomposables of CL(4): its `name` (`[b,d]_1`, `[b,d]_2`, `[b2,d2]_2 ⊔ [b1,d1]_1`, or `N1` … `N21`, [@hiraoka-nakashima-obayashi-and-xu-2023] Fig. 15), its `interval` (`None` for a non-interval) and its dimensions at the 8 vertices, index `(row − 1)·4 + column − 1`.

### `CLnIndecomposable`

```py
class CLnIndecomposable:
    name: str
    interval: Optional[LadderInterval]
    dimension_vector: tuple[int, ...]
    cl4_index: int
    cl4_name: str
```

An indecomposable of CL(n), `n <= 4`, through its extension by zero into CL(4): its `name` on CL(n) (`N[upper row/lower row]` by its CL(n) dimension vector for a non-interval when n < 4), its `interval` in CL(n) coordinates, its `dimension_vector` on CL(n) (index `(row − 1)·n + column − 1`), and `cl4_index` and `cl4_name` of its extension by zero.

### `FlatLadderFiltration`

```py
class FlatLadderFiltration:
    n: int
    offsets: np.ndarray
    vertices: np.ndarray
    lower: np.ndarray
    upper: np.ndarray
```

A ladder filtration in the flat form the engine takes and returns.

### `IntervalApproximation`

```py
class IntervalApproximation:
    n: int
    dim: int
    coeff: int
    intervals: tuple[LadderInterval, ...]
    compressed: np.ndarray
    delta: np.ndarray
    delta_tilde: np.ndarray
    has_negative: bool
```

The source-sink interval approximation of the homology in degree `dim` (arrays in interval order): `intervals` (every interval of CL(n): `[b,d]_1`, `[b,d]_2`, then two-row, each lexicographic), `compressed` (the ξss-compressed multiplicity, [@hiraoka-nakashima-obayashi-and-xu-2023] Definition 3.16), `delta` (δ, Definition 3.25; may be negative), `delta_tilde` (δ̃, Definition 4.5) and `has_negative` (by Proposition 6.2 the module then has a non-interval summand).

### `LadderFiltration`

```py
class LadderFiltration:
    n: int
    lower: Any
    upper: Any
    simplices: Optional[Sequence[Sequence[int]]] = None
    offsets: Any = None
    vertices: Any = None
```

A ladder filtration on CL(n). The simplices are given either as vertex lists (`simplices`) or flat (`offsets` of length count + 1 starting at 0, and the concatenated `vertices`), each simplex's vertices in any order (the engine sorts them). `lower[i]` / `upper[i]` is the column (1..n) at which simplex `i` enters the lower / upper row, 0 for never.

### `LadderInterval`

```py
class LadderInterval:
    upper: Optional[tuple[int, int]]
    lower: Optional[tuple[int, int]]
```

An interval of CL(n), [@hiraoka-nakashima-obayashi-and-xu-2023] (4.2): a run `(birth, last)` in the upper row, the lower row, or both with `upper.birth <= lower.birth <= upper.last <= lower.last`. Ends are inclusive.

### `Summand`

```py
class Summand(CLnIndecomposable):
    name: str
    interval: Optional[LadderInterval]
    dimension_vector: tuple[int, ...]
    cl4_index: int
    cl4_name: str
    multiplicity: int
```

A summand of a decomposition: an indecomposable and its multiplicity.

## Experimental: Prepared complexes and the augmented arrangement

From `topolab_tda.experimental`, the twin of `@topolab/tda/experimental`.

Experimental: may change or go away in any release. Each handle holds native memory until its `with` block ends, `dispose()` is called, or it is collected.

### `prepare_complex`

```py
def prepare_complex(complex: Any) -> PreparedComplex
```

**Experimental.** Validate, copy and prepare `complex` once, for repeated persistence queries (other fields, other `min_persistence` cutoffs).

The checks are those of `persistence`: a complex that `persistence` refuses, `prepare_complex` refuses with the same error. The snapshot is a copy: changing the input arrays afterwards does not change it. Every diagram is an independent copy and stays valid after disposal.

**Parameters**

- `complex`: The complex, as `persistence` takes it.

**Returns**

- `PreparedComplex`

**Raises**

- `TypeError, ValueError`: As `persistence`.

### `augmented_arrangement`

```py
def augmented_arrangement(presentation: Any) -> AugmentedArrangement
```

**Experimental.** The augmented arrangement of a presented module [@lesnick-and-wright-2015]: the lines of non-negative slope cut into cells, each with a barcode template, so that the barcode along any line costs locating its cell and one push per grade. Building it costs about one vineyard update per pair of cells and grades exchanged; the number of cells grows with the square of the number of anchors, so a large module is first coarsened (`coarsen_presentation`).

The arrangement is a copy, held in native memory until `dispose` (or until the handle is collected); every barcode is an independent copy and stays valid after disposal.

**Parameters**

- `presentation`: A `Presentation`, or a mapping with its fields.

**Returns**

- `AugmentedArrangement`

**Raises**

- `TypeError, ValueError`: A presentation as `bigraded_betti` refuses it; also a `ValueError` (`input too large:`) for an arrangement past the engine's limits (coarsen the presentation).

## Experimental: Types

### `AugmentedArrangement`

The augmented arrangement of a presented module, built once by `augmented_arrangement` and held in native memory, answering `fibered_barcode` from the barcode template of each line's cell. Use it as a context manager, or call `dispose` when done; the arrangement is also freed when the object is collected.

- `anchors` (property): The anchors kept, an `(k, 2)` array of grades: the least upper bounds of two incomparable grades whose order along a line decides the barcode. Each is a segment of the arrangement in the space of lines.
- `cells` (property): The number of cells (faces of the arrangement).
- `templates` (property): The number of distinct barcode templates among the cells.
- `disposed` (property): `True` once `dispose` has released the native arrangement.
- `fibered_barcode(lines: Lines) -> Union[FiberedBarcode, list[FiberedBarcode]]`

  The barcode along a line, or along each line of a list or tuple: the same arrays as `fibered_barcode(presentation, lines)`, read off the template of the line's cell. The lines are read as there. Every barcode is an independent copy.

  **Raises**

  - `RuntimeError`: The arrangement is disposed.
  - `TypeError, ValueError`: A line as `fibered_barcode` refuses it.
- `dispose() -> None`

  Release the native arrangement. Idempotent.
- `with` block: the handle is disposed when the block ends.

### `PreparedComplex`

A complex validated, copied and prepared once by `prepare_complex` (canonical simplex order and boundary indices held in native memory), answering `persistence` without repeating that work. Use it as a context manager, or call `dispose` when done; the snapshot is also freed when the object is collected.

- `size` (property): The number of simplices of the snapshot.
- `scale` (property): The scale of the snapshot's values, copied from the input (`'value'` when it had none).
- `disposed` (property): `True` once `dispose` has released the native snapshot.
- `persistence(*, coeff: int = 2, min_persistence: float = 0) -> Diagram`

  The persistence diagram of the snapshot: the same arrays, in the same order, as `persistence(complex, coeff=…, min_persistence=…)` of the complex as it was when it was prepared. Every call runs the reduction; no diagram is cached.

  **Raises**

  - `RuntimeError`: The handle is disposed.
  - `ValueError`: An option out of range.
- `dispose() -> None`

  Release the native snapshot. Idempotent.
- `with` block: the handle is disposed when the block ends.
