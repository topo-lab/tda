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
#: diagram: ``'edge_length'`` (an edge length, twice a ball radius: Rips,
#: ellipsoid Rips), ``'radius'`` (Čech, Delaunay–Čech, ellipsoid Čech),
#: ``'squared_radius'`` (alpha, coupled alpha, k-fold cover; negative at
#: weighted vertices), ``'squared_relaxation'`` (witness), ``'epsilon'``
#: (wing), ``'growth_radius'`` (box filtration), ``'value'`` (the caller's
#: own values: cubical complexes, a complex the caller builds, zigzags).
Scale = Literal[
    "edge_length",
    "radius",
    "squared_radius",
    "squared_relaxation",
    "epsilon",
    "growth_radius",
    "value",
]

SCALES: tuple[str, ...] = (
    "edge_length",
    "radius",
    "squared_radius",
    "squared_relaxation",
    "epsilon",
    "growth_radius",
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
class Flattened:
    """What ``flat_tolerance`` did to a cloud: it was projected onto its
    least-squares line (``rank`` 1) or plane (``rank`` 2), and no point
    moved farther than ``max_distance``."""

    rank: int
    max_distance: float


@_frozen
class FlattenableComplex(Complex):
    """The complex of ``alpha_complex`` or ``delaunay_cech_complex``;
    ``flattened`` is set only when ``flat_tolerance`` flattened the input."""

    flattened: Optional[Flattened] = None


@_frozen
class AlphaPersistence(BuilderPersistence):
    """The result of ``alpha_persistence``; ``flattened`` is set only when
    ``flat_tolerance`` flattened the input."""

    flattened: Optional[Flattened] = None


@_frozen
class KFoldCoverDiagnostics:
    """Numerical diagnostics of the k-fold cover builder.
    ``interval_anomalies`` must be 0."""

    mosaic_cells: int
    octahedra: int
    top_rhomboids: int
    clamped_cells: int
    exact_sign_fallbacks: int
    interval_anomalies: int
    used_exact_fallback: bool
    squared_radius_bound: float


@_frozen
class KFoldCoverComplex(Complex):
    """The k-fold cover complex; vertex ``i`` stands for the sorted k-subset
    ``mosaic_vertices[i]`` of the input points."""

    mosaic_vertices: tuple[tuple[int, ...], ...]
    diagnostics: KFoldCoverDiagnostics


@_frozen
class EllipsoidGeometry:
    """The ellipsoid fitted at one point: at value ``f`` of
    ``ellipsoid_rips_complex`` its semi-axes are ``(f / 2) * semi_axes``
    along the rows of ``frame``, at value ``r`` of
    ``ellipsoid_cech_complex`` ``r * semi_axes``."""

    center: F64
    frame: F64
    semi_axes: F64


WingNormalSource = Literal["supplied", "osculating", "tangent", "isolated"]


@_frozen
class WingGeometry:
    """One wing of the wing complex. ``outline`` holds the six offsets from
    ``point`` (A, B, C, D, C′, B′) at unit scale: at scale ε vertex ``v`` is
    ``point + ε * outline[v]``."""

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
    """Numerical diagnostics of the box filtration's growth engine.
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
    growth: float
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
    """The vines of a homotopy: vine ``v`` owns the knots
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
