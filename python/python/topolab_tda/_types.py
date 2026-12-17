"""The data the package takes and returns (internal module; the package
root re-exports the types).

Results are frozen dataclasses of NumPy arrays, numbers and strings, with
the fields of the npm package's result objects in snake_case. A diagram's
``pairs[k]`` is an ``(n, 2)`` float64 array of ``(birth, death)`` rows for
dimension ``k``, ``inf`` for a class that still persists at the end of the
filtration.
"""

from __future__ import annotations

from dataclasses import dataclass
from typing import Literal, Optional, Union

import numpy as np
from numpy.typing import NDArray

#: The quantity a filtration's values measure, carried by every complex and
#: diagram: ``'edge_length'`` (an edge length, twice a ball radius for Rips),
#: ``'twice_radius'`` (2r for Rips-type ellipsoid), ``'radius'`` (Čech, Delaunay–Čech, ellipsoid Čech),
#: ``'squared_radius'`` (ordinary and weighted alpha, coupled alpha, chromatic alpha
#: including nested layers, and the order-k Delaunay mosaic; negative at
#: weighted vertices), ``'alpha_square'`` (witness), ``'epsilon'``
#: (wing), ``'step_length'`` (box value j × step_size at step j), ``'value'`` (the caller's
#: own values: cubical complexes, a complex the caller builds, zigzags).
Scale = Literal[
    "edge_length",
    "twice_radius",
    "radius",
    "squared_radius",
    "alpha_square",
    "epsilon",
    "step_length",
    "value",
]

SCALES: tuple[str, ...] = (
    "edge_length",
    "twice_radius",
    "radius",
    "squared_radius",
    "alpha_square",
    "epsilon",
    "step_length",
    "value",
)

F64 = NDArray[np.float64]
I32 = NDArray[np.int32]
U32 = NDArray[np.uint32]
U8 = NDArray[np.uint8]

_frozen = dataclass(frozen=True, eq=False, kw_only=True)


@_frozen
class PointCloud:
    """``n`` points of ``d`` coordinates, row-major: ``coords[i * d + c]``.

    Every function that takes a point cloud also takes an ``(n, d)`` array,
    read as ``PointCloud(coords=array.reshape(-1), d=array.shape[1])``.
    """

    coords: F64
    d: int

    @property
    def array(self) -> F64:
        """The points as an ``(n, d)`` array (a view of ``coords``)."""
        return np.asarray(self.coords).reshape(-1, self.d)


@_frozen
class DistanceMatrix:
    """A dense ``n × n`` distance matrix: ``distances`` holds an ``(n, n)``
    array or its ``n²`` entries row-major. Only the strict lower triangle
    (row ``i``, column ``j < i``) is read; no entry may be NaN or negative
    (``inf`` is an absent edge).

    Only a ``DistanceMatrix`` is read as a matrix: a bare ``(n, n)`` array
    passed to ``rips_persistence`` or ``rips_complex`` is a point cloud of
    ``n`` points in ``n`` dimensions. Wrap it:
    ``rips_persistence(DistanceMatrix(distances=d))``."""

    distances: F64


@_frozen
class Complex:
    """A filtered simplicial complex as three arrays (CSR): simplex ``i`` is
    ``vertices[offsets[i]:offsets[i + 1]]``, its vertex ids increasing,
    entered at ``filtrations[i]``.

    Every builder lists its simplices by value (``-0`` equal to ``+0``),
    then by dimension, then lexicographically on the increasing vertex
    lists. Values never decrease, and every face comes before its cofaces.
    A function that takes a complex accepts each simplex's vertices in any
    order and any object with these three fields (a mapping included).
    """

    vertices: I32
    offsets: U32
    filtrations: F64
    scale: Scale = "value"


@_frozen
class ChromaticAlphaLayers:
    """A shared chromatic filtration and the ordered simplex indices in each layer."""

    complex: Complex
    rows: list[U32]


@_frozen
class Simplex:
    """One simplex: what ``materialize`` builds from a complex."""

    vertices: tuple[int, ...]
    filtration: float


@_frozen
class CubicalComplex:
    """Every cell of a T-construction cubical complex, in the order (value,
    cell dimension, bitmap position). ``cells[i]`` is a position in the
    bitmap, the grid of ``2 * shape[a] + 1`` positions along axis ``a``,
    numbered row-major: a cell's coordinate is odd along the axes it spans,
    and the pixel ``(p0, p1, …)`` is the cell ``(2 p0 + 1, 2 p1 + 1, …)``."""

    shape: tuple[int, ...]
    cells: U32
    dims: U8
    filtrations: F64
    scale: Literal["value"] = "value"


@_frozen
class Diagram:
    """A persistence diagram: ``pairs[k]`` is an ``(n, 2)`` array of the
    ``(birth, death)`` pairs of Hₖ, ``death = inf`` for a class that
    persists at the end of the filtration, one array per homology dimension
    from 0 to the highest the call computes (empty ones included). Pairs of
    length zero are left out, and with ``min_persistence`` every finite pair
    with ``death - birth <= min_persistence``."""

    pairs: tuple[F64, ...]
    scale: Scale
    coeff: int


@_frozen
class BuilderPersistence(Diagram):
    """The diagram of a builder's ``…_persistence`` function, and with
    ``complex=True`` the complex it was computed from."""

    complex: Optional[Complex] = None


@_frozen
class ProjectionInfo:
    """What ``relative_projection_tolerance`` did to a cloud: it was projected onto its
    least-squares line (``rank`` 1) or plane (``rank`` 2), and no point
    moved farther than ``max_distance``."""

    rank: int
    max_distance: float


@_frozen
class ComplexWithOptionalProjection(Complex):
    """The complex of ``alpha_complex`` or ``delaunay_cech_complex``;
    ``projection_info`` is set only when ``relative_projection_tolerance`` projects the input."""

    projection_info: Optional[ProjectionInfo] = None


@_frozen
class AlphaPersistence(BuilderPersistence):
    """The result of ``alpha_persistence``; ``projection_info`` is set only when
    ``relative_projection_tolerance`` projects the input."""

    projection_info: Optional[ProjectionInfo] = None


@_frozen
class OrderKDelaunayMosaicDiagnostics:
    """Numerical diagnostics of the order-k Delaunay mosaic builder.
    ``incomplete_rhomboid_intervals`` counts rhomboids without a radius and cells
    missing a vertex. It is zero in general position."""

    mosaic_cells: int
    octahedra: int
    top_rhomboids: int
    cells_with_nonfinite_squared_radius: int
    exact_sign_fallbacks: int
    incomplete_rhomboid_intervals: int
    used_exact_fallback: bool
    squared_radius_reference: float


@_frozen
class OrderKDelaunayMosaic(Complex):
    """The order-k Delaunay mosaic; vertex ``i`` stands for the sorted k-subset
    ``mosaic_vertices[i]`` of the input points."""

    mosaic_vertices: tuple[tuple[int, ...], ...]
    diagnostics: OrderKDelaunayMosaicDiagnostics


@_frozen
class EllipsoidGeometry:
    """The ellipsoid fitted at one point: at value ``f`` of
    ``rips_type_ellipsoid_complex`` its semi-axes are ``(f / 2) * semi_axes``
    along the rows of ``frame``, at value ``r`` of
    ``ellipsoidal_cech_complex`` ``r * semi_axes``."""

    center: F64
    frame: F64
    semi_axes: F64


WingNormalSource = Literal["supplied", "osculating", "tangent", "isolated"]


@_frozen
class WingGeometry:
    """One wing of the wing complex. ``outline`` holds the six offsets from
    ``point`` (A, B, C, D, C′, B′) at unit scale: at scale ε vertex ``v`` is
    ``point + ε * outline[v]``. For ``neighborhood_scale``, use the following convention.
    For fitted normals use the mean distance to the available k nearest other points plus 10⁻¹⁸. Use +∞ for supplied normals or an isolated point."""

    point: F64
    normal: F64
    normal_source: WingNormalSource
    curvature_radius: float
    neighborhood_scale: float
    outline: F64


@_frozen
class BoxExtent:
    """A box: its lower and its upper corner."""

    lower: F64
    upper: F64


@_frozen
class BoxFiltrationDiagnostics:
    """Numerical diagnostics of the box filtration's expansion engine.
    ``iteration_cap_hits`` must be 0."""

    expansions: int
    descent_steps: int
    iteration_cap_hits: int


@_frozen
class BoxFiltration(Complex):
    """The box filtration: the complex, the grid of values ``{0, step_size,
    …, num_steps * step_size}``, the diagnostics and, with ``boxes=True``,
    ``boxes[step][i]``, box ``i`` at value ``step * step_size``."""

    num_steps: int
    step_size: float
    weight: float
    max_birth_step: int
    num_edges: int
    diagnostics: BoxFiltrationDiagnostics
    boxes: Optional[tuple[tuple[BoxExtent, ...], ...]] = None


@_frozen
class RipsRepresentatives:
    """The representatives of the pairs of a Rips diagram. Representative
    ``i`` stands for pair ``pair_index[i]`` of dimension ``dims[i]``; its
    simplices are ``simplex_offsets[i]:simplex_offsets[i + 1]``, their
    coefficients at the same positions of ``coefficients`` and their vertex
    ids, ``dims[i] + 1`` per simplex, ascending, in
    ``vertices[vertex_offsets[i]:vertex_offsets[i + 1]]``."""

    kind: Literal["cycles", "cocycles"]
    dims: U8
    pair_index: U32
    births: F64
    deaths: F64
    simplex_offsets: U32
    vertex_offsets: U32
    vertices: I32
    coefficients: I32


@_frozen
class RipsPersistence(Diagram):
    """A Rips diagram, with the representatives when asked for."""

    representatives: Optional[RipsRepresentatives] = None


@_frozen
class RipsRepresentative:
    """One representative as an object (``materialize``)."""

    dim: int
    pair_index: int
    birth: float
    death: float
    simplices: tuple[tuple[int, ...], ...]
    coefficients: tuple[int, ...]
    vertices: tuple[int, ...]


@_frozen
class InsertOp:
    """An insertion of a cell into a zigzag (``insert_op``)."""

    cell: int
    boundary: tuple[int, ...]
    dim: int
    value: Optional[float] = None

    @property
    def type(self) -> Literal["insert"]:
        return "insert"


@_frozen
class RemoveOp:
    """A removal of a cell from a zigzag (``remove_op``)."""

    cell: int
    value: Optional[float] = None

    @property
    def type(self) -> Literal["remove"]:
        return "remove"


ZigzagOp = Union[InsertOp, RemoveOp]


@_frozen
class PackedZigzag:
    """Zigzag operations without one object per operation: each record is
    ``[kind, cell, dim, value, boundary_length, *boundary]``, ``kind`` 0 for
    an insertion and 1 for a removal (removals have dim 0 and no boundary).
    ``with_values``: the value column holds the operations' values."""

    records: F64
    with_values: bool = False


@_frozen
class ZigzagPersistence:
    """The diagram of a zigzag. ``index_pairs[k]``: the bars of Hₖ on
    operation indices, ``(birth, death)``: the class exists after operation
    ``birth`` and no longer after operation ``death``, ``inf`` when it
    persists after the last operation. ``pairs[k]``, set when every
    operation has a value: the bars on those values."""

    index_pairs: tuple[F64, ...]
    pairs: Optional[tuple[F64, ...]] = None
    scale: Literal["value"] = "value"
    coeff: Literal[2] = 2


@_frozen
class VolumeOptimalCycles:
    """Volume-optimal cycles. Result ``r`` is the pair ``(births[r],
    deaths[r])`` in dimension ``dim``; its volume is the ``(dim + 1)``-
    simplices in rows ``volume_offsets[r]:volume_offsets[r + 1]`` of
    ``volume_vertices`` (an ``(rows, dim + 2)`` array), its boundary the
    ``dim``-simplices in rows ``boundary_offsets[r]:boundary_offsets[r +
    1]`` of ``boundary_vertices`` (``(rows, dim + 1)``), and the cycle's
    distinct vertices ``cycle_vertices[cycle_vertex_offsets[r]:
    cycle_vertex_offsets[r + 1]]``. ``found[r]`` is 0 when the merge tree has
    no answer for the pair."""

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


@_frozen
class VolumeOptimalCycle:
    """One volume-optimal cycle as an object (``materialize``)."""

    dim: int
    birth: float
    death: float
    cycle_vertices: tuple[int, ...]
    cycle_simplices: tuple[tuple[int, ...], ...]
    volume_simplices: tuple[tuple[int, ...], ...]
    found: bool


@_frozen
class VineyardRepresentatives:
    """Representative cycles of a vineyard at requested times: ``r`` stands
    for vine ``vines[r]`` at time ``times[r]``; its cycle is
    ``cells[offsets[r]:offsets[r + 1]]`` with the coefficients at the same
    positions, in ``(-coeff/2, coeff/2]``."""

    times: F64
    vines: U32
    dims: U8
    births: F64
    deaths: F64
    offsets: U32
    cells: U32
    coefficients: I32


@_frozen
class Vineyard:
    """The vines of a homotopy: vine ``v`` owns the breakpoints
    ``offsets[v]:offsets[v + 1]`` of ``times``, ``births``, ``deaths``,
    ``birth_simplices`` and ``death_simplices`` (``-1`` for an essential
    class), in time order."""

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


@_frozen
class CubicalVineyard:
    """The vineyard of a sequence of images: the fields of ``Vineyard`` with
    bitmap positions (``birth_cells``, ``death_cells``) in place of simplex
    indices, and the images' common ``shape``."""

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
    scale: Literal["value"] = "value"
    representatives: Optional[VineyardRepresentatives] = None


@_frozen
class RipsVineyard(Vineyard):
    """The vineyard of a moving point cloud and its shared complex, valued
    as in ``clouds[0]``, which ``birth_simplices`` and ``death_simplices``
    index."""

    complex: Complex


@_frozen
class ImageBounds:
    """The region of the (birth, persistence) plane a persistence image
    covers."""

    birth_min: float
    birth_max: float
    pers_min: float
    pers_max: float


@_frozen
class PersistenceImage:
    """A persistence image: ``values[r, c]``, row ``r`` at persistence
    ``pers_min + (r + 1/2) (pers_max - pers_min) / rows`` (row 0 the
    lowest), column ``c`` at birth ``birth_min + (c + 1/2) (birth_max -
    birth_min) / columns``."""

    values: F64
    shape: tuple[int, int]
    bounds: ImageBounds


@_frozen
class DiagramMatching:
    """A distance between two diagrams and an optimal matching: row ``(i,
    j)`` of ``matching`` matches point ``i`` of ``D`` with point ``j`` of
    ``E``, ``-1`` for the diagonal. ``distance`` is ``inf`` (and
    ``matching`` empty) when the essential parts cannot be matched."""

    distance: float
    matching: I32


# ---------------------------------------------------------------------------
# Two-parameter persistence
# ---------------------------------------------------------------------------


@_frozen
class Presentation:
    """A minimal presentation of a two-parameter persistence module over
    Z/2: generators and relations with grades ``(x, y)``, and each relation
    as a sum of generators. Grades are stored as indices into the axes:
    generator ``i`` has the grade ``(xs[generators[i, 0]],
    ys[generators[i, 1]])``, and so has relation ``j`` with ``relations``.
    Relation ``j`` is the sum of the generators ``rows[offsets[j]:offsets[j +
    1]]``, increasing within a relation; relations are ordered by ``y``, then
    ``x``. A function that takes a presentation also takes a mapping with
    these fields, ``generators`` and ``relations`` as ``(n, 2)`` arrays or
    flat."""

    #: The distinct first coordinates of the grades, increasing.
    xs: F64
    #: The distinct second coordinates of the grades, increasing.
    ys: F64
    #: ``(x index, y index)`` for each generator, an ``(n, 2)`` array.
    generators: U32
    #: ``(x index, y index)`` for each relation, an ``(m, 2)`` array.
    relations: U32
    #: CSR offsets of the relations, ``m + 1`` entries.
    offsets: U32
    #: Generator indices of the relations.
    rows: U32
    #: The homology degree the module is of.
    degree: int


@_frozen
class Bifiltration:
    """A bifiltered cell complex: cell ``k`` has dimension ``dims[k]`` and
    the facets ``facets[offsets[k]:offsets[k + 1]]`` (cell indices; none for
    a vertex). Without ``grade_offsets`` each cell has one grade, row ``k``
    of ``grades``, and every facet's grade must be at most its cell's in both
    coordinates. With ``grade_offsets`` the bifiltration is multicritical:
    cell ``k`` is present from each of the grades in rows
    ``grade_offsets[k]:grade_offsets[k + 1]`` of ``grades`` on, and a facet
    must be present wherever its cell is. A mapping with these fields is
    read the same way."""

    #: The dimension of each cell.
    dims: U8
    #: ``(x, y)`` for each grade, an ``(n, 2)`` array (or flat).
    grades: F64
    #: CSR offsets of the facets, one more than the cells.
    offsets: U32
    #: Facets as cell indices.
    facets: U32
    #: Multicritical only: offsets of the cells' grades, one more than the
    #: cells, counted in grades.
    grade_offsets: Optional[U32] = None


@_frozen
class BigradedBetti:
    """The bigraded Betti numbers of a module and its Hilbert function.
    ``b0``, ``b1`` and ``b2`` are ``(k, 2)`` arrays of grades, one row per
    generator (ξ₀), relation (ξ₁) and relation among the relations (ξ₂),
    with multiplicity. ``hilbert[iy, ix]`` is the dimension of the module at
    ``(xs[ix], ys[iy])`` and at every point up to the next grid line on
    either axis; the module is zero below ``xs[0]`` or ``ys[0]``."""

    b0: F64
    b1: F64
    b2: F64
    #: The axes the Hilbert function is given on (the presentation's).
    xs: F64
    ys: F64
    #: A ``(len(ys), len(xs))`` array.
    hilbert: U32


@_frozen
class SliceLine:
    """A line of non-negative slope: through ``point`` along ``direction``
    (both coordinates non-negative, not both zero), or, when ``direction`` is
    ``None``, at ``angle`` degrees from the first axis (0 to 90). A dict
    with the keys ``point`` and ``direction`` or ``angle`` is read the same
    way."""

    point: tuple[float, float]
    direction: Optional[tuple[float, float]] = None
    angle: Optional[float] = None


@_frozen
class Barcode:
    """The barcode of a module along one line. ``pairs`` is an ``(n, 2)``
    array of ``(birth, death)`` in the line's parameter ``t``, the point of
    the line at ``t`` being ``point + t * direction``; ``death`` is ``inf``
    for a class that persists along the rest of the line. Sorted by birth,
    then death. ``direction`` is a unit vector."""

    pairs: F64
    point: tuple[float, float]
    direction: tuple[float, float]


@_frozen
class FirepMatrix:
    """One map of a ``Firep``: a column per generator of its source, with
    that generator's grade (row ``j`` of ``grades``, an ``(n, 2)`` array or
    flat) and its non-zero rows ``rows[offsets[j]:offsets[j + 1]]``, indices
    into the target's generators from 0. A mapping with these fields is read
    the same way."""

    grades: F64
    offsets: U32
    rows: U32


@_frozen
class Firep:
    """A chain complex of free bigraded modules ``C2 → C1 → C0`` over Z/2,
    RIVET's free implicit representation (FIRep): the module it presents is
    the homology at ``C1``. ``high`` is ``C2 → C1``, a column per generator
    of ``C2``; ``low`` is ``C1 → C0``, a column per generator of ``C1`` (its
    grades are those of ``C1``); ``low_rank`` is the number of generators of
    ``C0``. Every row of a column of ``high`` must have a grade at most the
    column's, and the two maps must compose to zero. A mapping with these
    fields is read the same way."""

    high: FirepMatrix
    low: FirepMatrix
    low_rank: int


#: The six kinds of RIVET input data file.
RivetDatatype = Literal["points", "points_fn", "metric", "metric_fn", "bifiltration", "firep"]


@_frozen
class RivetInput:
    """One RIVET input data file as data (``parse_rivet_input``). The kind
    of file decides which fields are set: ``points`` for ``'points'`` and
    ``'points_fn'``, ``distances`` (the full ``n × n`` matrix) for
    ``'metric'`` and ``'metric_fn'``, ``values`` (one function value per
    point) for ``'points_fn'`` and ``'metric_fn'``, and ``bifiltration`` or
    ``firep`` for those kinds. ``flags`` holds every flag of the file,
    ``--name value`` as ``name`` → ``'value'`` and a flag without a value as
    ``True``; ``max_distance`` is ``--maxdist`` as a number, ``inf`` when the
    flag is absent. It is data to read: ``rivet_presentation`` takes the text
    of the file."""

    datatype: RivetDatatype
    flags: dict[str, Union[str, bool]]
    max_distance: float
    points: Optional[PointCloud] = None
    distances: Optional[DistanceMatrix] = None
    values: Optional[F64] = None
    bifiltration: Optional[Bifiltration] = None
    firep: Optional[Firep] = None
