"""The filtered complexes, the shapes some of them are built from, and the
persistence of each builder's own complex in one call (internal module;
the package root re-exports the API)."""

from __future__ import annotations

import math
from collections.abc import Sequence
from typing import Any, Callable, Literal, Optional, TypeVar, Union, overload

import numpy as np

from . import _native
from ._args import Cloud, diagram_of, distance_matrix, extents, grid
from ._args import points as check_points
from ._check import (
    all_finite,
    bool_option,
    coeff as check_coeff,
    engine,
    f64,
    fill_doc,
    finite,
    relative_projection_tolerance as check_relative_projection_tolerance,
    int_,
    int_option,
    is_number,
    kind,
    min_persistence as check_min_persistence,
    non_negative,
    num,
    positive,
    sized,
)
from ._types import (
    AlphaPersistence,
    BoxExtent,
    BoxFiltration,
    BoxFiltrationDiagnostics,
    BuilderPersistence,
    Complex,
    CubicalComplex,
    ChromaticAlphaLayers,
    DistanceMatrix,
    EllipsoidGeometry,
    ComplexWithOptionalProjection,
    ProjectionInfo,
    OrderKDelaunayMosaic,
    OrderKDelaunayMosaicDiagnostics,
    WingGeometry,
)

C = TypeVar("C", bound=Complex)

_PERSISTENCE_PARAMETERS = """
    coeff
        The prime ``p`` of the coefficient field Z/p, from 2 to 2^31 − 1.
    complex
        Also return the complex, as the builder returns it.
    min_persistence
        Leave out the finite pairs with ``death - birth <= min_persistence``
        (GUDHI's ``min_persistence``); essential pairs are always kept. A
        finite number ``>= 0``; ``1e-12`` removes the bars one ulp long that
        rounding leaves on symmetric input such as a lattice."""


def _doc(f: Callable[..., Any]) -> Callable[..., Any]:
    if f.__doc__:
        f.__doc__ = fill_doc(f.__doc__, "persistence_parameters", _PERSISTENCE_PARAMETERS)
    return f


def _complex_of(raw: tuple[np.ndarray, np.ndarray, np.ndarray], scale: str) -> Complex:
    v, o, f = raw
    return Complex(vertices=v, offsets=o, filtrations=f, scale=scale)  # type: ignore[arg-type]


def _empty() -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    return np.zeros(0, np.int32), np.zeros(1, np.uint32), np.zeros(0, np.float64)


class _Fused:
    __slots__ = ("coeff", "complex", "min_persistence")

    def __init__(self, coeff: object, complex: object, min_persistence: object) -> None:
        self.coeff = check_coeff(coeff)
        self.complex = bool_option(complex, "complex", False)
        self.min_persistence = check_min_persistence(min_persistence)


def _persistence_of(
    raw: dict[str, Any],
    scale: str,
    f: _Fused,
    top: int,
    shape: Callable[[tuple[np.ndarray, np.ndarray, np.ndarray], dict[str, Any]], Complex],
) -> BuilderPersistence:
    pairs = raw["pairs"] if raw["pairs"] is not None else np.zeros(0)
    d = diagram_of(pairs, top, scale, f.coeff, f.min_persistence)
    if not f.complex:
        return BuilderPersistence(pairs=d.pairs, scale=d.scale, coeff=d.coeff)
    simplices = raw["simplices"] if raw["simplices"] is not None else _empty()
    return BuilderPersistence(pairs=d.pairs, scale=d.scale, coeff=d.coeff, complex=shape(simplices, raw))


def _cap(v: object, fallback: int, hi: int = 0x7FFFFFFF) -> int:
    return int_option(v, "max_simplex_dim", fallback, 0, hi)


# ---------------------------------------------------------------------------
# Rips
# ---------------------------------------------------------------------------


def rips_complex(points: Any, *, max_edge_length: float, max_simplex_dim: int = 3) -> Complex:
    """The Vietoris–Rips complex of a point cloud or of a distance matrix.

    Every point is a vertex at 0, every pair at distance ``<=
    max_edge_length`` an edge at that distance, every clique of up to
    ``max_simplex_dim + 1`` points a simplex at its longest edge. Built by
    the Rust core (clique enumeration over a sorted neighbour graph);
    distances in double precision in GUDHI's order, so the values are
    GUDHI's ``Rips_complex``'s, bit for bit. A distance matrix is read in
    its strict lower triangle; none of its entries may be NaN or negative
    (``inf`` is an absent edge). Complexes above 2^25 simplices are refused.

    Parameters
    ----------
    points
        A point cloud (an ``(n, d)`` array or a ``PointCloud``) or a
        ``DistanceMatrix``.
    max_edge_length
        The largest edge kept, positive (``inf`` keeps every pair).
    max_simplex_dim
        The largest simplex dimension, a non-negative integer.

    Returns
    -------
    Complex
        On the ``'edge_length'`` scale.

    Raises
    ------
    TypeError
        An input that is neither a point cloud nor a distance matrix.
    ValueError
        Non-finite coordinates, two points whose squared distance overflows
        double precision (rescale them), a negative or NaN distance, an
        option out of range, or a complex above the size limit (the message
        starts with ``input too large:``).
    """
    matrix = isinstance(points, DistanceMatrix)
    if matrix:
        data, n = distance_matrix(points, "points")
    else:
        c = check_points(points, "points", squared_distances=True)
    cutoff = positive(max_edge_length, "max_edge_length")
    cap = _cap(max_simplex_dim, 3)
    with engine("rips_complex"):
        if matrix:
            return _complex_of(_native.rips_complex_from_matrix(data, n, cutoff, cap), "edge_length")
        return _complex_of(_native.rips_complex(c.coords, c.d, cutoff, cap), "edge_length")


# ---------------------------------------------------------------------------
# Čech and Delaunay–Čech
# ---------------------------------------------------------------------------


def cech_complex(points: Any, *, max_radius: float, max_simplex_dim: int = 3) -> Complex:
    """The Čech complex of a point cloud of at least 2 points.

    Every vertex set whose smallest enclosing ball has radius ``<=
    max_radius``, up to ``max_simplex_dim``, valued by that radius (exact
    geometry; scale ``'radius'``). It grows combinatorially;
    ``cech_persistence`` computes its diagram below ``max_simplex_dim``
    on the Delaunay–Čech complex for points in dimensions 1 to 3. Where the input's
    ties are not exact in double precision, rounding can put a face a few
    ulps above a coface, and the builder raises such a coface to its faces'
    values (a face is never lowered), so the result is a filtration
    ``persistence`` accepts. Complexes above 2^25 simplices are refused
    while they are built.

    Parameters
    ----------
    points
        A point cloud of at least 2 points.
    max_radius
        The largest radius of a smallest enclosing ball, positive (``inf``
        allowed).
    max_simplex_dim
        The largest simplex dimension, a non-negative integer.

    Returns
    -------
    Complex
        On the ``'radius'`` scale.

    Raises
    ------
    ValueError
        Fewer than 2 points, non-finite coordinates, an option out of range,
        or a complex above the size limit (``input too large:``).
        If a nonzero radius rounds to zero or a radius overflows, a
        ``ValueError`` is raised. Rescale the points and the cutoff by the
        same factor.
    """
    c = check_points(points, "points", min=2)
    r = positive(max_radius, "max_radius")
    cap = _cap(max_simplex_dim, 3)
    with engine("cech_complex"):
        return _complex_of(_native.cech_complex(c.coords, c.d, r, cap), "radius")


@_doc
def cech_persistence(
    points: Any,
    *,
    max_radius: float,
    max_simplex_dim: int = 3,
    coeff: int = 2,
    complex: bool = False,
    min_persistence: float = 0,
) -> BuilderPersistence:
    """The persistence of the Čech complex of a point cloud
    (``cech_complex``), built and reduced in one call.

    In dimensions 1 to 3 it uses the Delaunay–Čech complex. Its diagram
    agrees with the full Čech diagram in homology dimensions below
    ``max_simplex_dim`` [1]. Above dimension 3 it uses the full Čech complex.
    Set ``complex=True`` to return the complex used in the computation.
    For Hₖ, set ``max_simplex_dim`` to at least k + 1. Missing simplices
    can leave cycles unfilled in the highest dimension retained.

    Parameters
    ----------
    points
        A point cloud of at least 2 points.
    max_radius
        The largest radius of a smallest enclosing ball, positive.
    max_simplex_dim
        The largest simplex dimension, a non-negative integer.
    {persistence_parameters}

    Returns
    -------
    BuilderPersistence
        On the ``'radius'`` scale.

    Raises
    ------
    ValueError
        As ``cech_complex``.

    References
    ----------
    [1] Bauer and Edelsbrunner 2017:
        https://topolab.ai/tda/docs/references/#bauer-and-edelsbrunner-2017
    """
    c = check_points(points, "points", min=2)
    r = positive(max_radius, "max_radius")
    cap = _cap(max_simplex_dim, 3)
    f = _Fused(coeff, complex, min_persistence)
    with engine("cech_persistence"):
        raw = _native.cech_pipeline(c.coords, c.d, r, cap, f.coeff, f.complex)
        return _persistence_of(raw, "radius", f, cap, lambda s, _: _complex_of(s, "radius"))


def _projection_info(raw: Optional[tuple[int, float]]) -> Optional[ProjectionInfo]:
    return None if raw is None else ProjectionInfo(rank=int(raw[0]), max_distance=float(raw[1]))


def _flattenable(s: tuple[np.ndarray, np.ndarray, np.ndarray], scale: str, f: Optional[ProjectionInfo]) -> ComplexWithOptionalProjection:
    v, o, fl = s
    return ComplexWithOptionalProjection(vertices=v, offsets=o, filtrations=fl, scale=scale, projection_info=f)  # type: ignore[arg-type]


def delaunay_cech_complex(
    points: Any,
    *,
    max_radius: float,
    max_simplex_dim: int = 3,
    relative_projection_tolerance: Optional[float] = None,
) -> ComplexWithOptionalProjection:
    """The Delaunay–Čech complex of points in dimension 1, 2 or 3.

    Every face of the Delaunay triangulation, valued by the radius of the
    smallest ball enclosing its vertices (for a simplex of both complexes
    the value ``cech_complex`` gives it, bit for bit; scale ``'radius'``).
    Its diagram agrees with the full Čech diagram below ``max_simplex_dim``.
    Repeated points keep their first copy. Cospherical points are triangulated by
    exact predicates with a symbolic perturbation of fixed priority, so the
    complex is a pure function of the input.

    Parameters
    ----------
    points
        A point cloud in dimension 1, 2 or 3.
    max_radius
        The largest enclosing-ball radius kept, positive (``inf`` keeps the
        whole triangulation).
    max_simplex_dim
        The largest simplex dimension, a non-negative integer.
    relative_projection_tolerance
        Opt-in flattening, a finite number ``>= 0``; default off. A cloud in
        2 or 3 dimensions of full exact affine rank whose least-squares line
        (tried first) or plane moves no point farther than
        ``relative_projection_tolerance`` times its extent (the largest distance from the
        centroid) is projected onto it, and the result is the exact
        Delaunay–Čech complex of the projected points, with ``projection_info``.
        Exactly flat input is never changed.

    Returns
    -------
    ComplexWithOptionalProjection

    Raises
    ------
    ValueError
        Points not in dimension 1 to 3, non-finite coordinates, or an option
        out of range.
        If a nonzero radius rounds to zero or a radius overflows, a
        ``ValueError`` is raised. Rescale the points and the cutoff by the
        same factor.
    """
    c = check_points(points, "points", dims=(1, 2, 3))
    r = positive(max_radius, "max_radius")
    cap = _cap(max_simplex_dim, 3)
    flat = check_relative_projection_tolerance(relative_projection_tolerance)
    with engine("delaunay_cech_complex"):
        s, fl = _native.delaunay_cech_complex(c.coords, c.d, r, cap, flat)
        return _flattenable(s, "radius", _projection_info(fl))


# ---------------------------------------------------------------------------
# Alpha
# ---------------------------------------------------------------------------


def _alpha_args(points: Any, weights: Any, max_squared_radius: Any, relative_projection_tolerance: Any) -> tuple[np.ndarray, float, float]:
    c = check_points(points, "points", dims=(3,))
    w = None if weights is None else f64(weights, "weights")
    if w is not None:
        sized(w.size, c.n, "weights", "one weight per point")
        bad = ~(np.isfinite(w) & (w >= 0))
        if bad.any():
            i = int(np.argmax(bad))
            from ._check import js_number

            raise ValueError(f"weights[{i}] must be finite and non-negative, got {js_number(w[i])}")
    m = math.inf if max_squared_radius is None else positive(max_squared_radius, "max_squared_radius")
    flat = check_relative_projection_tolerance(relative_projection_tolerance)
    coords = np.zeros((c.n, 4))
    coords[:, :3] = c.coords.reshape(c.n, 3)
    if w is not None:
        coords[:, 3] = w
    return coords.reshape(-1), (m if math.isfinite(m) else 0.0), flat


def alpha_complex(
    points: Any,
    *,
    weights: Optional[Any] = None,
    max_squared_radius: float = math.inf,
    relative_projection_tolerance: Optional[float] = None,
) -> ComplexWithOptionalProjection:
    """The (weighted) alpha complex of points in three dimensions, over
    their exact regular triangulation.

    Values are squared radii (scale ``'squared_radius'``). A vertex enters at minus its weight only when the site lies in its own power cell. Of the points at one position the heaviest is the vertex
    (the smallest index on a tie); the others are hidden, as are points
    whose power cell is empty. Without a cutoff, near-degenerate input can
    end with astronomically large values for the last tetrahedra, genuine
    values but rarely wanted; the filtration is monotone, so a cutoff leaves
    a closed complex.

    Parameters
    ----------
    points
        A point cloud in three dimensions.
    weights
        The weight of each point, a squared radius (finite, non-negative):
        the regular triangulation's weight. Default all 0, the unweighted
        alpha complex.
    max_squared_radius
        Drop the simplices valued above this squared radius, positive
        (``inf`` keeps all).
    relative_projection_tolerance
        Opt-in flattening, a finite number ``>= 0``; default off. A cloud of
        full exact affine rank whose least-squares line (tried first) or
        plane moves no point farther than ``relative_projection_tolerance`` times its
        extent is projected onto it, and the result is the exact (weighted)
        alpha complex of the projected points, weights unchanged, with
        ``projection_info``. Exactly flat input is never changed.

    Returns
    -------
    ComplexWithOptionalProjection

    Raises
    ------
    ValueError
        Points not in three dimensions, non-finite coordinates, a weight
        that is negative or not finite, or an option out of range.
        If a nonzero squared radius rounds to zero or a squared radius
        overflows, a ``ValueError`` is raised. Rescale the points by a factor
        and the weights and cutoff by its square.
    """
    coords, cutoff, flat = _alpha_args(points, weights, max_squared_radius, relative_projection_tolerance)
    with engine("alpha_complex"):
        s, fl = _native.weighted_alpha_complex(coords, cutoff, flat)
        return _flattenable(s, "squared_radius", _projection_info(fl))


@_doc
def alpha_persistence(
    points: Any,
    *,
    weights: Optional[Any] = None,
    max_squared_radius: float = math.inf,
    relative_projection_tolerance: Optional[float] = None,
    coeff: int = 2,
    complex: bool = False,
    min_persistence: float = 0,
) -> AlphaPersistence:
    """Builds and reduces the alpha complex in one call to compute persistent
    homology up to dimension 3, with the same squared-radius range check as
    ``alpha_complex``.

    Parameters
    ----------
    points, weights, max_squared_radius, relative_projection_tolerance
        As ``alpha_complex``.
    {persistence_parameters}

    Returns
    -------
    AlphaPersistence
        On the ``'squared_radius'`` scale; ``projection_info`` when
        ``relative_projection_tolerance`` projects the input.

    Raises
    ------
    ValueError
        As ``alpha_complex``.
    """
    coords, cutoff, flat = _alpha_args(points, weights, max_squared_radius, relative_projection_tolerance)
    f = _Fused(coeff, complex, min_persistence)
    with engine("alpha_persistence"):
        raw = _native.weighted_alpha_pipeline(coords, cutoff, f.coeff, f.complex, flat)
        fl = _projection_info(raw["projection_info"])
        p = _persistence_of(raw, "squared_radius", f, 3, lambda s, _: _flattenable(s, "squared_radius", fl))
    return AlphaPersistence(pairs=p.pairs, scale=p.scale, coeff=p.coeff, complex=p.complex, projection_info=fl)


def _chromatic(points, colors, max_squared_radius, max_simplex_dim, coupled,
               encoding="subset-x-and-complement", layers=None):
    c = check_points(points, "points", dims=(2, 3))
    if colors is None or isinstance(colors, (str, bytes)) or not hasattr(colors, "__len__"):
        expected = "0s and 1s" if coupled else "unsigned integers"
        raise TypeError(f"colors must be an array of {expected}, got {kind(colors)}")
    sized(len(colors), c.n, "colors", "one colour per point")
    col = np.empty(c.n, dtype=np.float64)
    for i, x in enumerate(colors):
        if not is_number(x):
            raise TypeError(f"colors[{i}] must be a number, got {kind(x)}")
        if coupled and x not in (0, 1):
            from ._check import js_number
            raise ValueError(f"colors[{i}] must be 0 or 1, got {js_number(x)}")
        col[i] = int_(x, f"colors[{i}]", 0, 0xffffffff)
        if layers is not None and col[i] >= layers:
            raise ValueError("layer index outside layer count")
    cutoff = math.inf if max_squared_radius is None else non_negative(max_squared_radius, "max_squared_radius")
    limit = c.d + 1 if coupled else 5
    cap = _cap(max_simplex_dim, limit, limit)
    if encoding not in ("subset-x-and-complement", "subset-x-and-all-points"):
        raise ValueError("encoding must be subset-x-and-complement or subset-x-and-all-points")
    with engine("coupled_alpha_complex" if coupled else "chromatic_alpha_complex"):
        raw = _native.chromatic_alpha_complex(
            c.coords, c.d, col, cutoff, cap, encoding == "subset-x-and-all-points"
        )
    return _complex_of(raw, "squared_radius"), col


@overload
def chromatic_alpha_complex(points: Any, *, colors: Any, layers: None = None, max_squared_radius: float = math.inf, max_simplex_dim: Optional[int] = None) -> Complex: ...
@overload
def chromatic_alpha_complex(points: Any, *, colors: Any, layers: int, max_squared_radius: float = math.inf, max_simplex_dim: Optional[int] = None) -> ChromaticAlphaLayers: ...


def chromatic_alpha_complex(points: Any, *, colors: Any, layers: Optional[int] = None,
                            max_squared_radius: float = math.inf,
                            max_simplex_dim: Optional[int] = None) -> Union[Complex, ChromaticAlphaLayers]:
    """Construct the chromatic Delaunay mosaic with squared empty-stack radii [10](https://topolab.ai/tda/docs/references/#cultrera-di-montesano-et-al).

    Parameters
    ----------
    points, colors
        Planar or spatial points and one unsigned integer colour per point.
    layers
        Number of layers, including layers with no new points. Each colour
        is the index of the first layer containing its point, starting at zero.
    max_squared_radius, max_simplex_dim
        Inclusive squared cutoff and largest output simplex dimension.
        Omit the dimension for the full complex.

    Returns
    -------
    Complex or ChromaticAlphaLayers
        By default, the complex. With ``layers``, return the complex and
        rows of global simplex indices in filtration order. Row j uses
        colours 0 through j. Inclusions preserve indices.

    Raises
    ------
    ValueError
        The label count differs from the point count, a colour is invalid,
        or there are more than four nonempty colours in 2D or three in 3D.
        When supplied, ``layers`` must be a positive integer and every
        label must be less than ``layers``.
    TypeError
        A label is not numeric.
    """
    count = None if layers is None else int_(layers, "layers", 1, 0xffffffff)
    complex, labels = _chromatic(points, colors, max_squared_radius, max_simplex_dim, False, layers=count)
    if count is None:
        return complex
    entry = np.maximum.reduceat(labels[complex.vertices], complex.offsets[:-1])
    return ChromaticAlphaLayers(complex=complex, rows=[np.flatnonzero(entry <= j).astype(np.uint32) for j in range(count)])


def coupled_alpha_complex(points: Any, *, colors: Any, max_squared_radius: float = math.inf,
                          max_simplex_dim: Optional[int] = None, encoding: str = "subset-x-and-complement") -> Complex:
    """Construct coupled alpha for X and its complement or X and all points in 2D or 3D [37](https://topolab.ai/tda/docs/references/#reani-and-bobrowski-2021).

    Parameters
    ----------
    points, colors
        Planar or spatial points labelled 0 for the subset X and 1 for its complement.
    encoding
        Use ``"subset-x-and-complement"`` to keep the input vertices, or
        ``"subset-x-and-all-points"`` to place X before the entire input cloud.
    max_squared_radius, max_simplex_dim
        Inclusive squared cutoff and largest output simplex dimension.
        Omit the dimension for the full complex.

    Raises
    ------
    ValueError
        The label count differs from the point count, a label is outside
        {0, 1}, or the encoding is unknown.
    TypeError
        A label is not numeric.
    """
    return _chromatic(points, colors, max_squared_radius, max_simplex_dim, True, encoding)[0]


def chromatic_subcomplex_indices(complex: Complex, colors: Any, subset: Any) -> np.ndarray:
    """Return global simplex indices of the chromatic subcomplex induced by the selected colours, in filtration order.

    Parameters
    ----------
    complex, colors, subset
        The full complex, its input labels, and the selected colours.

    Raises
    ------
    ValueError
        A vertex is missing its colour.
    """
    labels = np.asarray(colors)
    if np.any(complex.vertices < 0) or np.any(complex.vertices >= len(labels)):
        raise ValueError("missing vertex colour")
    included = np.isin(labels, subset)[complex.vertices]
    if not len(included):
        return np.empty(0, dtype=np.uint32)
    return np.flatnonzero(np.logical_and.reduceat(included, complex.offsets[:-1])).astype(np.uint32)


# ---------------------------------------------------------------------------
# Witness
# ---------------------------------------------------------------------------


def witness_complex(points: Any, *, num_landmarks: int, max_alpha_square: float, max_simplex_dim: int = 3) -> Complex:
    """The Euclidean (relaxed weak) witness complex of a point cloud [1],
    relaxed as in [2], on squared distances.

    A set of landmarks is a simplex at the smallest ``a <=
    max_alpha_square`` at which it and its faces are a-witnessed, a
    witness w a-witnessing it when its squared distance to the farthest of
    them is at most ``a`` more than its squared distance to the nearest
    other landmark (scale ``'alpha_square'``). Landmarks are chosen by
    deterministic farthest-point sampling; vertex ids index the landmarks in
    selection order, not the input points. The strong witness complex is
    not implemented.

    Parameters
    ----------
    points
        A point cloud.
    num_landmarks
        The number of landmarks, a positive integer.
    max_alpha_square
        The largest relaxation ``a`` (a squared length), non-negative.
    max_simplex_dim
        The largest simplex dimension, a non-negative integer.

    Returns
    -------
    Complex

    Raises
    ------
    ValueError
        Non-finite coordinates, two points whose squared distance overflows
        (rescale them), or an option out of range.

    References
    ----------
    [1] de Silva and Carlsson 2004:
        https://topolab.ai/tda/docs/references/#de-silva-and-carlsson-2004
    [2] Boissonnat, Guibas and Oudot 2009:
        https://topolab.ai/tda/docs/references/#boissonnat-guibas-and-oudot-2009
    """
    c = check_points(points, "points", squared_distances=True)
    k = int_(num_landmarks, "num_landmarks", 1)
    a = non_negative(max_alpha_square, "max_alpha_square")
    cap = _cap(max_simplex_dim, 3)
    with engine("witness_complex"):
        return _complex_of(_native.witness_complex(c.coords, c.d, k, a, cap), "alpha_square")


# ---------------------------------------------------------------------------
# Order-k Delaunay mosaic
# ---------------------------------------------------------------------------


def _kfold_args(points: Any, k: Any, max_squared_radius: Any, max_simplex_dim: Any) -> tuple[Cloud, int, float, int]:
    c = check_points(points, "points", dims=(3,))
    kk = int_(k, "k", 1)
    if c.n < kk + 3:
        raise ValueError(f"points must hold at least k + 3 points (k = {kk}), got {c.n}")
    m = math.inf if max_squared_radius is None else positive(max_squared_radius, "max_squared_radius")
    return c, kk, (m if math.isfinite(m) else 0.0), _cap(max_simplex_dim, 3)


def _kfold_of(s: tuple[np.ndarray, np.ndarray, np.ndarray], x: dict[str, Any]) -> OrderKDelaunayMosaic:
    flat = x["mosaic_vertices"].tolist()
    width = int(x["mosaic_width"])
    count = int(x["mosaic_count"])
    mosaic = tuple(tuple(flat[i * width : (i + 1) * width]) for i in range(count))
    v, o, f = s
    return OrderKDelaunayMosaic(
        vertices=v,
        offsets=o,
        filtrations=f,
        scale="squared_radius",
        mosaic_vertices=mosaic,
        diagnostics=OrderKDelaunayMosaicDiagnostics(
            mosaic_cells=int(x["num_mosaic_cells"]),
            octahedra=int(x["num_octahedra"]),
            top_rhomboids=int(x["num_top_rhomboids"]),
            cells_with_nonfinite_squared_radius=int(x["num_cells_with_nonfinite_squared_radius"]),
            exact_sign_fallbacks=int(x["num_exact_sign_fallbacks"]),
            incomplete_rhomboid_intervals=int(x["num_incomplete_rhomboid_intervals"]),
            used_exact_fallback=bool(x["used_exact_fallback"]),
            squared_radius_reference=float(x["squared_radius_reference"]),
        ),
    )


def order_k_delaunay_mosaic(
    points: Any, *, k: int, max_squared_radius: float = math.inf, max_simplex_dim: int = 3
) -> OrderKDelaunayMosaic:
    """The order-k Delaunay mosaic of unweighted points in three dimensions.

    Filtered by the squared radius function
    (scale ``'squared_radius'``), it models the k-fold cover at each radius [1]. ``k = 1`` is the alpha
    complex. The input must be genuinely three-dimensional and must not
    repeat a point; exactly cospherical input that makes two order-k sites
    coincide (an integer grid from ``k = 2``) is refused: perturb it. The
    mosaic is a pure function of the input. Vertex ids index
    ``mosaic_vertices``, not the input points.

    Parameters
    ----------
    points
        A point cloud in three dimensions, at least ``k + 3`` points.
    k
        The cover multiplicity, a positive integer.
    max_squared_radius
        Drop the simplices valued above this squared radius, positive
        (``inf`` keeps all).
    max_simplex_dim
        The largest simplex dimension, a non-negative integer.

    Returns
    -------
    OrderKDelaunayMosaic
        The complex, the k-subset of the input each vertex stands for, and
        the diagnostics.

    Raises
    ------
    ValueError
        Points not in three dimensions, too few points, a repeated point,
        degenerate or cospherical input, or an option out of range.

    References
    ----------
    [1] Edelsbrunner and Osang 2018:
        https://topolab.ai/tda/docs/references/#edelsbrunner-and-osang-2018
    """
    c, kk, cutoff, cap = _kfold_args(points, k, max_squared_radius, max_simplex_dim)
    with engine("order_k_delaunay_mosaic"):
        s, x = _native.order_k_delaunay_mosaic(c.coords, kk, cutoff, cap)
        return _kfold_of(s, x)


@_doc
def order_k_delaunay_mosaic_persistence(
    points: Any,
    *,
    k: int,
    max_squared_radius: float = math.inf,
    max_simplex_dim: int = 3,
    coeff: int = 2,
    complex: bool = False,
    min_persistence: float = 0,
) -> BuilderPersistence:
    """The persistence of ``order_k_delaunay_mosaic``, built and reduced in one
    call: homology up to ``max_simplex_dim``.

    Parameters
    ----------
    points, k, max_squared_radius, max_simplex_dim
        As ``order_k_delaunay_mosaic``.
    {persistence_parameters}

    Returns
    -------
    BuilderPersistence
        On the ``'squared_radius'`` scale; ``complex`` is a
        ``OrderKDelaunayMosaic``.

    Raises
    ------
    ValueError
        As ``order_k_delaunay_mosaic``.
    """
    c, kk, cutoff, cap = _kfold_args(points, k, max_squared_radius, max_simplex_dim)
    f = _Fused(coeff, complex, min_persistence)
    with engine("order_k_delaunay_mosaic_persistence"):
        raw = _native.order_k_delaunay_mosaic_pipeline(c.coords, kk, cutoff, cap, f.coeff, f.complex)
        return _persistence_of(raw, "squared_radius", f, cap, _kfold_of)


# ---------------------------------------------------------------------------
# Ellipsoids
# ---------------------------------------------------------------------------


def _ellipsoid_args(points: Any, neighbors: Any, axes: Any) -> tuple[Cloud, int, float]:
    c = check_points(points, "points", dims=(2, 3), min=2, squared_distances=True)
    nb = int_(neighbors, "neighbors", 2)
    if axes == "pca" and isinstance(axes, str):
        return c, nb, 0.0
    if not is_number(axes):
        raise TypeError(f"axes must be a number or 'pca', got {kind(axes)}")
    if not math.isfinite(axes) or axes < 1:
        from ._check import js_number

        raise ValueError(f"axes must be a finite ratio >= 1 or 'pca', got {js_number(axes)}")
    return c, nb, float(axes)


def ellipsoids(points: Any, *, neighbors: int, axes: Union[float, Literal["pca"]]) -> list[EllipsoidGeometry]:
    """The ellipsoids the two ellipsoid complexes fit at every point (the
    same fitting, so a drawing matches the complex).

    Parameters
    ----------
    points
        A point cloud in two or three dimensions, at least 2 points.
    neighbors
        The local PCA neighbourhood size, an integer ``>= 2`` (it counts the
        point itself and is clamped to the number of points).
    axes
        The semi-axes [1], §2.1: a tangent-to-normal ratio ``q >= 1`` (the
        ``d - 1`` tangent semi-axes have length 1, the normal one ``1/q``),
        or ``'pca'``, the semi-axes from the normalized local singular values
        with a 1e-4 floor (the paper's Appendix 8.1).

    Returns
    -------
    list of EllipsoidGeometry
        One per point: ``center`` (the point itself), ``frame`` (``(d, d)``,
        one row per principal axis in descending order of local variance)
        and ``semi_axes`` (descending, ``semi_axes[0] == 1``).

    Raises
    ------
    ValueError
        Points not in 2 or 3 dimensions, fewer than 2 points, or an option
        out of range.

    References
    ----------
    [1] Canova et al.: https://topolab.ai/tda/docs/references/#canova-et-al
    """
    c, nb, ratio = _ellipsoid_args(points, neighbors, axes)
    with engine("ellipsoids"):
        flat = _native.ellipsoid_geometry(c.coords, c.d, nb, ratio)
    d = c.d
    stride = 2 * d + d * d
    rows = flat.reshape(-1, stride)
    return [
        EllipsoidGeometry(
            center=r[:d].copy(),
            frame=r[d : d + d * d].reshape(d, d).copy(),
            semi_axes=r[d + d * d :].copy(),
        )
        for r in rows
    ]


def rips_type_ellipsoid_complex(
    points: Any,
    *,
    neighbors: int,
    axes: Union[float, Literal["pca"]],
    max_filtration: Optional[float] = None,
    max_simplex_dim: int = 2,
) -> Complex:
    """The Rips-type ellipsoid complex of points in two or three dimensions
    [1].

    Each point gets an ellipsoid from a local PCA frame, an edge appears
    when two ellipsoids first touch, and higher simplices come from flag
    expansion: a flag complex, as the paper builds it (Definition 2.2), not
    a nerve. Values are twice the birth radius, on the 2r scale
    (``'twice_radius'``), so ``axes=1`` (balls) reproduces ``rips_complex``.
    Complexes above 2^25 simplices are refused. Without
    ``max_filtration``, or with one at which the centroid of the points
    lies in every ellipsoid, the count of every set of at most
    ``max_simplex_dim + 1`` points is checked before any pair is solved.

    Parameters
    ----------
    points, neighbors, axes
        As ``ellipsoids``.
    max_filtration
        Drop the simplices valued above this value of 2r (inclusive cutoff), positive (``inf``
        keeps all). Default none: no cutoff.
    max_simplex_dim
        The largest simplex dimension, a non-negative integer.

    Returns
    -------
    Complex

    Raises
    ------
    ValueError
        As ``ellipsoids``, or a complex above the size limit (``input too
        large:``).
        If a nonzero edge length rounds to zero or an edge length overflows, a
        ``ValueError`` is raised. Rescale the points and the cutoff by the
        same factor.

    References
    ----------
    [1] Canova et al.: https://topolab.ai/tda/docs/references/#canova-et-al
    """
    c, nb, ratio = _ellipsoid_args(points, neighbors, axes)
    cutoff = _cutoff(max_filtration, "max_filtration")
    cap = _cap(max_simplex_dim, 2)
    with engine("rips_type_ellipsoid_complex"):
        return _complex_of(_native.rips_type_ellipsoid_complex(c.coords, c.d, nb, ratio, cap, cutoff), "twice_radius")


@_doc
def rips_type_ellipsoid_persistence(
    points: Any,
    *,
    neighbors: int,
    axes: Union[float, Literal["pca"]],
    max_filtration: Optional[float] = None,
    max_simplex_dim: int = 2,
    coeff: int = 2,
    complex: bool = False,
    min_persistence: float = 0,
) -> BuilderPersistence:
    """The persistence of ``rips_type_ellipsoid_complex``, built and reduced in
    one call: homology up to ``max_simplex_dim``.

    Parameters
    ----------
    points, neighbors, axes, max_filtration, max_simplex_dim
        As ``rips_type_ellipsoid_complex``.
    {persistence_parameters}

    Returns
    -------
    BuilderPersistence
        On the ``'twice_radius'`` scale.

    Raises
    ------
    ValueError
        As ``rips_type_ellipsoid_complex``.
    """
    c, nb, ratio = _ellipsoid_args(points, neighbors, axes)
    cutoff = _cutoff(max_filtration, "max_filtration")
    cap = _cap(max_simplex_dim, 2)
    f = _Fused(coeff, complex, min_persistence)
    with engine("rips_type_ellipsoid_persistence"):
        raw = _native.rips_type_ellipsoid_pipeline(c.coords, c.d, nb, ratio, cap, cutoff, f.coeff, f.complex)
        return _persistence_of(raw, "twice_radius", f, cap, lambda s, _: _complex_of(s, "twice_radius"))


def _cutoff(v: Any, name: str) -> float:
    """An optional positive cutoff as the ellipsoid engines take it: the
    npm package passes 0 when the option is omitted and the value itself
    (``Infinity`` included) when given."""
    return 0.0 if v is None else positive(v, name)


def ellipsoidal_cech_complex(
    points: Any,
    *,
    neighbors: int,
    axes: Union[float, Literal["pca"]],
    max_radius: Optional[float] = None,
    max_simplex_dim: int = 2,
) -> Complex:
    """The ellipsoidal Čech complex, a nerve [1].

    The ellipsoids of ``rips_type_ellipsoid_complex``, but a simplex enters only
    when the ellipsoids of all its vertices share a point, at the smallest
    radius at which they do (scale ``'radius'``). The ellipsoids are convex,
    so the cover is good and the nerve lemma applies: its persistence is the
    persistence of the growing union of ellipsoids. It is a subcomplex of
    ``rips_type_ellipsoid_complex`` on the same input, each shared simplex
    entering no earlier here (at half the value, on the radius scale), and
    ``axes=1`` reproduces ``cech_complex``, simplex for simplex, with values
    equal to within a few ulps (measured to 1.8e-16 in 2D and 3.0e-16 in
    3D). Complexes above 2^25 simplices are refused while they are built.

    Parameters
    ----------
    points, neighbors, axes
        As ``ellipsoids``.
    max_radius
        Drop the simplices valued above this radius, positive (``inf`` keeps
        all). Default none: every triple reaches the solver, so pass one.
    max_simplex_dim
        The largest simplex dimension, a non-negative integer.

    Returns
    -------
    Complex

    Raises
    ------
    ValueError
        As ``ellipsoids``, or a complex above the size limit (``input too
        large:``).
        If a nonzero radius rounds to zero or a radius overflows, a
        ``ValueError`` is raised. Rescale the points and the cutoff by the
        same factor.

    References
    ----------
    [1] Giunti, Hill and Ye: https://topolab.ai/tda/docs/references/#giunti-hill-and-ye
    """
    c, nb, ratio = _ellipsoid_args(points, neighbors, axes)
    cutoff = _cutoff(max_radius, "max_radius")
    cap = _cap(max_simplex_dim, 2)
    with engine("ellipsoidal_cech_complex"):
        return _complex_of(_native.ellipsoidal_cech_complex(c.coords, c.d, nb, ratio, cap, cutoff), "radius")


@_doc
def ellipsoidal_cech_persistence(
    points: Any,
    *,
    neighbors: int,
    axes: Union[float, Literal["pca"]],
    max_radius: Optional[float] = None,
    max_simplex_dim: int = 2,
    coeff: int = 2,
    complex: bool = False,
    min_persistence: float = 0,
) -> BuilderPersistence:
    """The persistence of ``ellipsoidal_cech_complex``, built and reduced in
    one call: homology up to ``max_simplex_dim``.

    Parameters
    ----------
    points, neighbors, axes, max_radius, max_simplex_dim
        As ``ellipsoidal_cech_complex``.
    {persistence_parameters}

    Returns
    -------
    BuilderPersistence
        On the ``'radius'`` scale.

    Raises
    ------
    ValueError
        As ``ellipsoidal_cech_complex``.
    """
    c, nb, ratio = _ellipsoid_args(points, neighbors, axes)
    cutoff = _cutoff(max_radius, "max_radius")
    cap = _cap(max_simplex_dim, 2)
    f = _Fused(coeff, complex, min_persistence)
    with engine("ellipsoidal_cech_persistence"):
        raw = _native.ellipsoidal_cech_pipeline(c.coords, c.d, nb, ratio, cap, cutoff, f.coeff, f.complex)
        return _persistence_of(raw, "radius", f, cap, lambda s, _: _complex_of(s, "radius"))


# ---------------------------------------------------------------------------
# Wings
# ---------------------------------------------------------------------------

_WING_NORMAL_SOURCES = ("supplied", "osculating", "tangent", "isolated")


def _wing_args(points: Any, q: Any, theta: Any, normals: Any) -> tuple[Cloud, float, float, np.ndarray]:
    from ._check import js_number

    c = check_points(points, "points", dims=(2,), min=2)
    qq = num(q, "q")
    if not (0 <= qq <= 1):
        raise ValueError(f"q must lie in [0, 1], got {js_number(qq)}")
    th = num(theta, "theta")
    if not (th > 0 and th <= math.pi / 2):
        raise ValueError(f"theta must lie in (0, π/2], got {js_number(th)}")
    if is_number(normals):
        return c, float(qq), float(th), np.array([int_(normals, "normals", 2)], dtype=np.float64)
    if normals is None:
        raise TypeError("normals must be a neighbour count or the unit normals, got None")
    nm = f64(normals, "normals")
    sized(nm.size, 2 * c.n, "normals", "two coordinates per point")
    all_finite(nm, "normals")
    return c, float(qq), float(th), nm


def wings(points: Any, *, q: float, theta: float, normals: Any) -> list[WingGeometry]:
    """The wings ``wing_complex`` builds, for drawing them; the same normals
    the complex uses, so a drawing matches the diagram.

    Estimated normals carry the failure modes the source paper [1] does not
    address (it works with exact normals): at an inflection the wing can
    point the wrong way, noise can reverse a wing, and k has to sit between
    the noise and the feature scale.

    Parameters
    ----------
    points
        A point cloud in two dimensions, at least 2 points.
    q
        Ratio of the shared half-segment to ε, in [0, 1].
    theta
        The wing angle θ in radians, in (0, π/2].
    normals
        The unit normal at every point (an ``(n, 2)`` array or ``[x0, y0,
        x1, y1, …]``), or the number of nearest neighbours (an integer ``>=
        2``) from which to estimate them by an osculating-circle fit ([1],
        Eq. 3.1).

    Returns
    -------
    list of WingGeometry
        ``normal_source`` is ``'supplied'`` (the caller's, normalised),
        ``'osculating'`` (the fit), ``'tangent'`` (the fit was singular or
        its radius exceeded 1e6 times the local scale, so the 90° rotation
        of the PCA tangent pointing away from the neighbourhood centroid) or
        ``'isolated'`` (no neighbours: ``+e_x``, a placeholder).

    Raises
    ------
    ValueError
        Points not in two dimensions, fewer than 2 points, or an option out
        of range.

    References
    ----------
    [1] Weng and Zhao 2026: https://topolab.ai/tda/docs/references/#weng-and-zhao-2026
    """
    c, qq, th, nm = _wing_args(points, q, theta, normals)
    with engine("wings"):
        flat = _native.wing_geometry(c.coords, qq, th, nm)
    out = []
    for r in flat.reshape(-1, 19):
        code = int(r[4])
        if not (0 <= code < 4) or code != r[4]:
            raise RuntimeError(f"unknown normal provenance code {r[4]}")
        out.append(
            WingGeometry(
                point=r[0:2].copy(),
                normal=r[2:4].copy(),
                normal_source=_WING_NORMAL_SOURCES[code],  # type: ignore[arg-type]
                curvature_radius=float(r[5]),
                neighborhood_scale=float(r[6]),
                outline=r[7:19].reshape(6, 2).copy(),
            )
        )
    return out


def wing_complex(
    points: Any,
    *,
    q: float,
    theta: float,
    normals: Any,
    max_epsilon: float = math.inf,
    max_simplex_dim: int = 3,
) -> Complex:
    """The (q, θ)-wing complex at scale ε of a planar point cloud, a flag
    complex (not a nerve) [1].

    Pair births are analytic; the 1-skeleton is expanded to a flag complex
    by the Rust core. The (q, θ)-wing at scale ε has a shared half-segment of length qε and wing edges of length ε at angle θ. Values on the wing scale ε (``'epsilon'``).

    Parameters
    ----------
    points, q, theta, normals
        As ``wings``.
    max_epsilon
        Drop the edges that enter above this ε, positive.
    max_simplex_dim
        The largest simplex dimension, a non-negative integer.

    Returns
    -------
    Complex

    Raises
    ------
    ValueError
        As ``wings``.

    References
    ----------
    [1] Weng and Zhao 2026: https://topolab.ai/tda/docs/references/#weng-and-zhao-2026
    """
    c, qq, th, nm = _wing_args(points, q, theta, normals)
    eps = math.inf if max_epsilon is None else positive(max_epsilon, "max_epsilon")
    cap = _cap(max_simplex_dim, 3)
    with engine("wing_complex"):
        return _complex_of(_native.wing_complex(c.coords, qq, th, nm, cap, eps), "epsilon")


@_doc
def wing_persistence(
    points: Any,
    *,
    q: float,
    theta: float,
    normals: Any,
    max_epsilon: float = math.inf,
    max_simplex_dim: int = 3,
    coeff: int = 2,
    complex: bool = False,
    min_persistence: float = 0,
) -> BuilderPersistence:
    """The persistence of ``wing_complex``, built and reduced in one call:
    homology up to ``max_simplex_dim``.

    Parameters
    ----------
    points, q, theta, normals, max_epsilon, max_simplex_dim
        As ``wing_complex``.
    {persistence_parameters}

    Returns
    -------
    BuilderPersistence
        On the ``'epsilon'`` scale.

    Raises
    ------
    ValueError
        As ``wing_complex``.
    """
    c, qq, th, nm = _wing_args(points, q, theta, normals)
    eps = math.inf if max_epsilon is None else positive(max_epsilon, "max_epsilon")
    cap = _cap(max_simplex_dim, 3)
    f = _Fused(coeff, complex, min_persistence)
    with engine("wing_persistence"):
        raw = _native.wing_pipeline(c.coords, qq, th, nm, cap, eps, f.coeff, f.complex)
        return _persistence_of(raw, "epsilon", f, cap, lambda s, _: _complex_of(s, "epsilon"))


# ---------------------------------------------------------------------------
# Box filtration
# ---------------------------------------------------------------------------


def _box_args(points: Any, step_size: Any, weight: Any, max_steps: Any, max_simplex_dim: Any, boxes: Any) -> tuple[Cloud, float, float, int, int, bool]:
    from ._check import js_number

    c = check_points(points, "points", dims=(2, 3))
    step = finite(step_size, "step_size")
    if not (step > 0):
        raise ValueError(f"step_size must be positive, got {js_number(step)}")
    g = num(weight, "weight")
    if not (0 <= g <= 1):
        raise ValueError(f"weight must lie in [0, 1], got {js_number(g)}")
    steps = 0 if max_steps is None else int_(max_steps, "max_steps", 1)
    return c, step, float(g), steps, _cap(max_simplex_dim, 3), bool_option(boxes, "boxes", False)


def _box_of(d: int, with_boxes: bool) -> Callable[[tuple[np.ndarray, np.ndarray, np.ndarray], dict[str, Any]], BoxFiltration]:
    def shape(s: tuple[np.ndarray, np.ndarray, np.ndarray], x: dict[str, Any]) -> BoxFiltration:
        boxes = None
        if with_boxes:
            steps, count = int(x["num_steps"]), int(x["num_boxes"])
            e = x["box_extents"].reshape(steps + 1, count, 2 * d)
            boxes = tuple(
                tuple(BoxExtent(lower=e[j, b, :d].copy(), upper=e[j, b, d:].copy()) for b in range(count))
                for j in range(steps + 1)
            )
        v, o, f = s
        return BoxFiltration(
            vertices=v,
            offsets=o,
            filtrations=f,
            scale="step_length",
            num_steps=int(x["num_steps"]),
            step_size=float(x["step_size"]),
            weight=float(x["alpha"]),
            max_birth_step=int(x["max_birth_step"]),
            num_edges=int(x["num_edges"]),
            boxes=boxes,
            diagnostics=BoxFiltrationDiagnostics(
                expansions=int(x["num_expansions"]),
                descent_steps=int(x["num_descent_steps"]),
                iteration_cap_hits=int(x["num_iteration_cap_hits"]),
            ),
        )

    return shape


def box_filtration(
    points: Any,
    *,
    step_size: float,
    weight: float,
    max_steps: Optional[int] = None,
    max_simplex_dim: int = 3,
    boxes: bool = False,
) -> BoxFiltration:
    """The box filtration of points in two or three dimensions, a nerve [1].

    Every point starts as a degenerate box and grows, a step at a time,
    inside the ℓ∞ ball of radius ``j * step_size`` around itself (scale
    ``'step_length'``), following the paper's rule: expansion is worth taking
    when it covers other points (each worth ``weight``) for less than it
    costs in added width (each unit worth ``1 - weight``). Simplices enter
    when their boxes first intersect; boxes have the Helly property, so the
    flag complex of the intersection graph is the nerve.

    Every value is a multiple of ``step_size``: compare diagrams only at
    equal ``step_size``. Deterministic, bit for bit: the steps are integer
    and the intersection tests exact. Duplicate, collinear and coincident
    points are accepted. The build holds every box at every step, whether
    or not ``boxes`` returns them: ``(num_steps + 1) * n * 2d`` box
    coordinates of 2^28 or more are refused (a larger ``step_size`` or a
    smaller ``max_steps`` takes fewer steps).

    Parameters
    ----------
    points
        A point cloud in two or three dimensions.
    step_size
        π > 0, finite: the step length and the grid of values.
    weight
        The weight α, in [0, 1]: 0 never grows (the discrete
        complex); 1 grows every box to its whole neighbourhood (the ℓ∞ Rips
        filtration on the grid). The paper's experiments use about 0.5.
    max_steps
        Stop after this many steps, a positive integer. Default: the paper's
        m, the first step whose neighbourhood covers the whole cloud.
    max_simplex_dim
        The largest simplex dimension, a non-negative integer.
    boxes
        Also return every box at every step.

    Returns
    -------
    BoxFiltration

    Raises
    ------
    ValueError
        Points not in 2 or 3 dimensions, non-finite coordinates, an option
        out of range, or too many box coordinates (``input too large:``).

    References
    ----------
    [1] Alvarado, Gupta and Krishnamoorthy:
        https://topolab.ai/tda/docs/references/#alvarado-gupta-and-krishnamoorthy
    """
    c, step, g, steps, cap, with_boxes = _box_args(points, step_size, weight, max_steps, max_simplex_dim, boxes)
    with engine("box_filtration"):
        s, x = _native.box_filtration(c.coords, c.d, step, g, steps, cap, with_boxes)
        return _box_of(c.d, with_boxes)(s, x)


@_doc
def box_filtration_persistence(
    points: Any,
    *,
    step_size: float,
    weight: float,
    max_steps: Optional[int] = None,
    max_simplex_dim: int = 3,
    boxes: bool = False,
    coeff: int = 2,
    complex: bool = False,
    min_persistence: float = 0,
) -> BuilderPersistence:
    """The persistence of ``box_filtration``, built and reduced in one call:
    homology up to ``max_simplex_dim``. The step limit of
    ``box_filtration`` applies, with ``boxes`` true or false.

    Parameters
    ----------
    points, step_size, weight, max_steps, max_simplex_dim, boxes
        As ``box_filtration``.
    {persistence_parameters}

    Returns
    -------
    BuilderPersistence
        On the ``'step_length'`` scale; ``complex`` is a
        ``BoxFiltration``.

    Raises
    ------
    ValueError
        As ``box_filtration``.
    """
    c, step, g, steps, cap, with_boxes = _box_args(points, step_size, weight, max_steps, max_simplex_dim, boxes)
    f = _Fused(coeff, complex, min_persistence)
    with engine("box_filtration_persistence"):
        raw = _native.box_filtration_pipeline(c.coords, c.d, step, g, steps, cap, with_boxes, f.coeff, f.complex)
        return _persistence_of(raw, "step_length", f, cap, _box_of(c.d, with_boxes))


# ---------------------------------------------------------------------------
# Cubical
# ---------------------------------------------------------------------------


def cubical_complex(image: Any) -> CubicalComplex:
    """Every cell of the cubical complex of an image or a volume,
    T-construction: each value on a top-dimensional cell, every lower cell
    at the smallest value of the top cells containing it. By the Rust core:
    the cells, values and order of GUDHI's ``Bitmap_cubical_complex``.

    Parameters
    ----------
    image
        The values, an array of 1 to 16 axes in NumPy's order, all finite.

    Returns
    -------
    CubicalComplex

    Raises
    ------
    ValueError
        A value that is not finite or more than 16 axes.
    """
    values, shape = grid(image, "image")
    with engine("cubical_complex"):
        cells, dims, filtrations = _native.cubical_complex(extents(shape), values)
    return CubicalComplex(shape=shape, cells=cells, dims=dims, filtrations=filtrations)

