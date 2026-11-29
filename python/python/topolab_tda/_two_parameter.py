"""Two-parameter persistent homology over Z/2: minimal presentations,
bigraded Betti numbers, the Hilbert function, the fibered barcode (the
barcode along a line) and coarsening onto a grid (internal module; the
package root re-exports the API)."""

from __future__ import annotations

import math
from collections.abc import Mapping, Sequence
from typing import Any, Union, overload

import numpy as np

from . import _native
from ._args import distance_matrix
from ._args import points as check_points
from ._check import (
    U32_MAX,
    all_finite,
    engine,
    f64,
    f64_flat,
    field_of,
    finite,
    int_,
    integers,
    is_number,
    js_number,
    kind,
    non_negative,
    sized,
)
from ._types import (
    Bifiltration,
    BigradedBetti,
    DistanceMatrix,
    FiberedBarcode,
    Firep,
    FirepMatrix,
    Presentation,
    SliceLine,
)

REFS = "https://topolab.ai/tda/docs/references/"

#: One line, or a list or tuple of lines.
Lines = Union[SliceLine, Mapping[str, Any], Sequence[Union[SliceLine, Mapping[str, Any]]]]

# ---------------------------------------------------------------------------
# Arguments
# ---------------------------------------------------------------------------


def record(v: object, name: str, cls: type) -> None:
    """A data object: an instance of ``cls`` or a mapping with its fields;
    anything else is a ``TypeError``."""
    if not isinstance(v, (cls, Mapping)):
        raise TypeError(f"{name} must be a {cls.__name__} or a mapping with its fields, got {kind(v)}")


def _array(v: object, name: str) -> None:
    if v is None or isinstance(v, (str, bytes)) or np.ndim(v) == 0:  # type: ignore[arg-type]
        raise TypeError(f"{name} must be an array, got {kind(v)}")


def floats(v: object, key: str, name: str) -> np.ndarray:
    """The field ``key`` of ``v``: an array of numbers of any shape, flat
    float64 in C order."""
    x = field_of(v, key)
    _array(x, name)
    return f64_flat(x, name)


def indices(v: object, key: str, name: str, hi: int = U32_MAX, dtype: Any = np.uint32) -> np.ndarray:
    """The field ``key`` of ``v``: an array of integers from 0 to ``hi`` of
    any shape, flat ``dtype`` in C order."""
    x = field_of(v, key)
    _array(x, name)
    return integers(x, name, 0, hi, dtype)


def presentation_args(p: object, name: str) -> tuple[np.ndarray, ...]:
    """The six arrays of a presentation, as the engine reads them."""
    record(p, name, Presentation)
    return (
        floats(p, "xs", f"{name}.xs"),
        floats(p, "ys", f"{name}.ys"),
        indices(p, "generators", f"{name}.generators"),
        indices(p, "relations", f"{name}.relations"),
        indices(p, "offsets", f"{name}.offsets"),
        indices(p, "rows", f"{name}.rows"),
    )


def presentation_of(raw: tuple[np.ndarray, ...], degree: Any) -> Presentation:
    xs, ys, generators, relations, offsets, rows = raw
    return Presentation(
        xs=xs,
        ys=ys,
        generators=generators.reshape(-1, 2),
        relations=relations.reshape(-1, 2),
        offsets=offsets,
        rows=rows,
        degree=degree,
    )


def _space(points: object) -> tuple[bool, np.ndarray, int]:
    """A point cloud or a distance matrix: whether it is a matrix, its flat
    data, and its dimension (a cloud) or number of points (a matrix)."""
    if isinstance(points, DistanceMatrix):
        data, n = distance_matrix(points, "points")
        return True, data, n
    c = check_points(points, "points")
    return False, c.coords, c.d


def _count(matrix: bool, data: np.ndarray, k: int) -> int:
    return k if matrix else data.size // k


def _pair(v: object) -> bool:
    """A sequence of two items (a list, a tuple or a one-dimensional array)."""
    if isinstance(v, np.ndarray):
        return v.ndim == 1 and v.size == 2
    return isinstance(v, Sequence) and not isinstance(v, (str, bytes)) and len(v) == 2


def _hypot(x: float, y: float) -> float:
    """``Math.hypot(x, y)`` as V8 computes it, for two finite non-negative
    numbers not both zero: both divided by the larger, the squares added
    with Kahan's compensation, the root multiplied back. Python's
    ``math.hypot`` rounds differently in the last bit, and the unit
    direction must be the npm package's to the bit."""
    big = max(x, y)
    total = 0.0
    carry = 0.0
    for v in (x, y):
        n = v / big
        term = n * n - carry
        t = total + term
        carry = (t - total) - term
        total = t
    return math.sqrt(total) * big


def line_of(line: object, name: str) -> tuple[float, float, float, float]:
    """``(px, py, dx, dy)`` with a unit direction."""
    if not isinstance(line, (SliceLine, Mapping)):
        raise TypeError(f"{name} must be a SliceLine or a dict with point and direction or angle, got {kind(line)}")
    point = field_of(line, "point")
    if not _pair(point):
        raise TypeError(f"{name}.point must be [x, y], got {kind(point)}")
    px = finite(point[0], f"{name}.point[0]")  # type: ignore[index]
    py = finite(point[1], f"{name}.point[1]")  # type: ignore[index]
    direction = field_of(line, "direction")
    if direction is not None:
        if not _pair(direction):
            raise TypeError(f"{name}.direction must be [dx, dy], got {kind(direction)}")
        dx = non_negative(direction[0], f"{name}.direction[0]")
        dy = non_negative(direction[1], f"{name}.direction[1]")
        if not math.isfinite(dx) or not math.isfinite(dy) or (dx == 0 and dy == 0):
            raise ValueError(f"{name}.direction must be finite and not zero, got [{js_number(dx)}, {js_number(dy)}]")
    else:
        angle = finite(field_of(line, "angle"), f"{name}.angle")
        if angle < 0 or angle > 90:
            raise ValueError(f"{name}.angle must be between 0 and 90 degrees, got {js_number(angle)}")
        # 0, 45 and 90 exactly: the pushes of (a, b) and (b, a) then agree.
        if angle == 0:
            dx, dy = 1.0, 0.0
        elif angle == 90:
            dx, dy = 0.0, 1.0
        elif angle == 45:
            dx, dy = 1.0, 1.0
        else:
            r = (angle * math.pi) / 180
            dx, dy = math.cos(r), math.sin(r)
    norm = _hypot(dx, dy)
    return px, py, dx / norm, dy / norm


def lines_of(lines: object) -> tuple[bool, np.ndarray]:
    """One line or a list or tuple of lines as ``[px, py, dx, dy, …]``, and
    whether it was a list."""
    many = isinstance(lines, (list, tuple))
    items = list(lines) if many else [lines]  # type: ignore[call-overload]
    flat = np.zeros(4 * len(items))
    for i, line in enumerate(items):
        flat[4 * i : 4 * i + 4] = line_of(line, f"lines[{i}]" if many else "line")
    return many, flat


def barcodes_of(pairs: np.ndarray, offsets: np.ndarray, flat: np.ndarray, many: bool) -> Any:
    rows = pairs.reshape(-1, 2)
    out = []
    for i in range(flat.size // 4):
        out.append(
            FiberedBarcode(
                pairs=rows[int(offsets[i]) : int(offsets[i + 1])].copy(),
                point=(float(flat[4 * i]), float(flat[4 * i + 1])),
                direction=(float(flat[4 * i + 2]), float(flat[4 * i + 3])),
            )
        )
    return out if many else out[0]


# ---------------------------------------------------------------------------
# Presentations
# ---------------------------------------------------------------------------


def function_rips_presentation(
    points: Any,
    values: Any,
    *,
    degree: int = 1,
    max_edge_length: float = math.inf,
) -> Presentation:
    """The minimal presentation of the degree-``degree`` homology of the
    function-Rips bifiltration of a point cloud or a distance matrix, over
    Z/2: the simplex on a set of points is present at ``(a, r)`` when every
    point has function value ``<= a`` and every pair is at distance
    ``<= r``. ``values[i]`` is the function at point ``i`` (for instance a
    codensity, so that dense regions come first).

    Degrees 0, 1 and 2 never build the complex (degrees 0 and 1 take
    thousands of points, degree 2 hundreds); higher degrees build it up to
    dimension ``degree + 1``. The presentation is computed by the bigraded
    reduction of [1] with the column queue of [2].

    Parameters
    ----------
    points
        A point cloud (an ``(n, d)`` array or a ``PointCloud``) or a
        ``DistanceMatrix``.
    values
        One finite function value per point.
    degree
        The homology degree, an integer from 0 to 254.
    max_edge_length
        The largest edge kept, non-negative; ``inf`` keeps every pair.

    Returns
    -------
    Presentation

    Raises
    ------
    TypeError
        An input that is neither a point cloud nor a distance matrix, or
        values that are not numbers.
    ValueError
        Non-finite coordinates or values, a negative or NaN distance, not
        one value per point, an option out of range, or an input over a size
        limit (the message starts with ``input too large:``).

    References
    ----------
    [1] Lesnick and Wright 2022: https://topolab.ai/tda/docs/references/#lesnick-and-wright-2022
    [2] Kerber and Rolle 2021: https://topolab.ai/tda/docs/references/#kerber-and-rolle-2021
    """
    matrix, data, k = _space(points)
    n = _count(matrix, data, k)
    fn = f64(values, "values")
    sized(fn.size, n, "values", "one function value per point")
    all_finite(fn, "values")
    d = int_(degree, "degree", 0, 254)
    threshold = non_negative(max_edge_length, "max_edge_length")
    with engine("function_rips_presentation"):
        if matrix:
            raw = _native.function_rips_presentation_from_matrix(data, n, fn, threshold, d)
        else:
            raw = _native.function_rips_presentation(data, k, fn, threshold, d)
    return presentation_of(raw, d)


def degree_rips_presentation(
    points: Any,
    *,
    degree: int = 1,
    max_edge_length: float = math.inf,
) -> Presentation:
    """The minimal presentation of the degree-``degree`` homology of the
    degree-Rips bifiltration of a point cloud or a distance matrix, over
    Z/2: at ``(−k, r)``, the Rips complex at scale ``r`` on the points with
    at least ``k`` other points within ``r``.

    The first coordinate is minus the degree, so that the complex grows
    along both axes; it needs no function on the points. Every simplex has
    one grade per degree its points reach, so the cost grows with the number
    of simplices times the number of points: for small clouds (about 60
    points in degree 1 take a second).

    Parameters
    ----------
    points
        A point cloud (an ``(n, d)`` array or a ``PointCloud``) or a
        ``DistanceMatrix``.
    degree
        The homology degree, an integer from 0 to 254.
    max_edge_length
        The largest edge kept, non-negative; degrees are counted among the
        edges kept. ``inf`` keeps every pair.

    Returns
    -------
    Presentation

    Raises
    ------
    TypeError
        An input that is neither a point cloud nor a distance matrix.
    ValueError
        Non-finite coordinates, a negative or NaN distance, an option out of
        range, or an input over a size limit (the message starts with
        ``input too large:``).

    References
    ----------
    [1] Lesnick and Wright 2022: https://topolab.ai/tda/docs/references/#lesnick-and-wright-2022
    """
    matrix, data, k = _space(points)
    d = int_(degree, "degree", 0, 254)
    threshold = non_negative(max_edge_length, "max_edge_length")
    with engine("degree_rips_presentation"):
        if matrix:
            raw = _native.degree_rips_presentation_from_matrix(data, k, threshold, d)
        else:
            raw = _native.degree_rips_presentation(data, k, threshold, d)
    return presentation_of(raw, d)


def bifiltration_presentation(bifiltration: Any, *, degree: int = 1) -> Presentation:
    """The minimal presentation of the degree-``degree`` homology of any
    bifiltered cell complex, one grade a cell or several, over Z/2.

    Without ``grade_offsets`` every cell has one grade and every facet's
    grade must be at most its cell's in both coordinates; with it the
    bifiltration is multicritical, and a facet must be present wherever its
    cell is (see ``Bifiltration``).

    Parameters
    ----------
    bifiltration
        A ``Bifiltration``, or a mapping with its fields: ``dims`` (integers
        from 0 to 255), ``grades``, ``offsets``, ``facets`` and optionally
        ``grade_offsets``.
    degree
        The homology degree, an integer from 0 to 254.

    Returns
    -------
    Presentation

    Raises
    ------
    TypeError
        A bifiltration that is not a ``Bifiltration`` or a mapping, or a
        field that is not an array of numbers.
    ValueError
        An index out of range, a grade that is not finite, offsets that do
        not frame the facets or the grades, a facet of the wrong dimension or
        present at fewer grades than its cell, a degree out of range, or an
        input over a size limit; the message names the cell.

    References
    ----------
    [1] Lesnick and Wright 2022: https://topolab.ai/tda/docs/references/#lesnick-and-wright-2022
    """
    record(bifiltration, "bifiltration", Bifiltration)
    dims = indices(bifiltration, "dims", "bifiltration.dims", 255, np.uint8)
    grades = floats(bifiltration, "grades", "bifiltration.grades")
    offsets = indices(bifiltration, "offsets", "bifiltration.offsets")
    facets = indices(bifiltration, "facets", "bifiltration.facets")
    d = int_(degree, "degree", 0, 254)
    if field_of(bifiltration, "grade_offsets") is not None:
        grade_offsets = indices(bifiltration, "grade_offsets", "bifiltration.grade_offsets")
        with engine("bifiltration_presentation"):
            raw = _native.multicritical_presentation(dims, grade_offsets, grades, offsets, facets, d)
        return presentation_of(raw, d)
    with engine("bifiltration_presentation"):
        raw = _native.bifiltration_presentation(dims, grades, offsets, facets, d)
    return presentation_of(raw, d)


def _firep_matrix(v: object, name: str) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    record(v, name, FirepMatrix)
    return (
        floats(v, "grades", f"{name}.grades"),
        indices(v, "offsets", f"{name}.offsets"),
        indices(v, "rows", f"{name}.rows"),
    )


def firep_presentation(firep: Any, *, degree: int = 1) -> Presentation:
    """The minimal presentation of the homology of a chain complex of free
    bigraded modules ``C2 → C1 → C0`` at its middle (RIVET's FIRep input),
    over Z/2.

    Parameters
    ----------
    firep
        A ``Firep``, or a mapping with its fields ``high``, ``low`` (each a
        ``FirepMatrix`` or a mapping) and ``low_rank``.
    degree
        The homology degree recorded in the result, an integer from 0 to
        254 (the module is the homology at ``C1`` whatever it is).

    Returns
    -------
    Presentation

    Raises
    ------
    TypeError
        A FIRep or a map that is not one or a mapping, or a field that is not
        an array of numbers or a number.
    ValueError
        A row out of range or listed twice, a grade that is not finite, a
        row of ``high`` whose grade is above its column's, maps that do not
        compose to zero, offsets that do not frame the rows, or an option out
        of range.

    References
    ----------
    [1] Lesnick and Wright 2022: https://topolab.ai/tda/docs/references/#lesnick-and-wright-2022
    """
    record(firep, "firep", Firep)
    high = _firep_matrix(field_of(firep, "high"), "firep.high")
    low = _firep_matrix(field_of(firep, "low"), "firep.low")
    low_rank = int_(field_of(firep, "low_rank"), "firep.low_rank", 0)
    d = int_(degree, "degree", 0, 254)
    with engine("firep_presentation"):
        raw = _native.firep_presentation(*high, *low, low_rank)
    return presentation_of(raw, d)


# ---------------------------------------------------------------------------
# Reading a presentation
# ---------------------------------------------------------------------------


def _grades(xs: np.ndarray, ys: np.ndarray, grid: np.ndarray) -> np.ndarray:
    g = grid.reshape(-1, 2).astype(np.intp)
    return np.ascontiguousarray(np.column_stack((xs[g[:, 0]], ys[g[:, 1]])), dtype=np.float64)


def bigraded_betti(presentation: Any) -> BigradedBetti:
    """The bigraded Betti numbers ξ₀, ξ₁, ξ₂ of a presented module (the
    grades of the generators, the relations and the relations among
    relations, with multiplicity) and its Hilbert function, the dimension of
    the module at every point of the plane, over Z/2.

    Parameters
    ----------
    presentation
        A ``Presentation``, or a mapping with its fields.

    Returns
    -------
    BigradedBetti

    Raises
    ------
    TypeError
        A presentation that is not one or a mapping, or a field that is not
        an array of numbers.
    ValueError
        A presentation the engine refuses: axes that are not finite and
        strictly increasing, a grade outside the axes, relations out of
        order, or a relation with a generator that does not exist, is listed
        out of order or has a larger grade.

    References
    ----------
    [1] Lesnick and Wright 2022: https://topolab.ai/tda/docs/references/#lesnick-and-wright-2022
    """
    p = presentation_args(presentation, "presentation")
    xs, ys, generators, relations = p[0], p[1], p[2], p[3]
    with engine("bigraded_betti"):
        syzygies, hilbert = _native.presentation_invariants(*p)
    return BigradedBetti(
        b0=_grades(xs, ys, generators),
        b1=_grades(xs, ys, relations),
        b2=_grades(xs, ys, syzygies),
        xs=xs,
        ys=ys,
        hilbert=hilbert.reshape(ys.size, xs.size),
    )


@overload
def fibered_barcode(presentation: Any, lines: Union[SliceLine, Mapping[str, Any]]) -> FiberedBarcode: ...
@overload
def fibered_barcode(presentation: Any, lines: Sequence[Union[SliceLine, Mapping[str, Any]]]) -> list[FiberedBarcode]: ...
def fibered_barcode(presentation: Any, lines: Lines) -> Union[FiberedBarcode, list[FiberedBarcode]]:
    """The fibered barcode of a presented module: its barcode along each
    given line of non-negative slope, over Z/2. Restricted to such a line,
    a two-parameter module is a one-parameter module, and this is its
    barcode, in the line's parameter (each grade pushed to the first point
    of the line above it, as in [1]). One line gives one barcode; a list or
    tuple of lines a list of barcodes, in one call.

    A line given by ``angle`` other than 0, 45 or 90 degrees takes its
    direction from ``math.cos`` and ``math.sin``, which may differ from the
    npm package's in the last bit (as the npm package's differ between
    JavaScript engines); a ``direction`` gives the npm package's unit vector
    to the bit.

    Parameters
    ----------
    presentation
        A ``Presentation``, or a mapping with its fields.
    lines
        A ``SliceLine`` or a dict with ``point`` and ``direction`` or
        ``angle``, or a list or tuple of them.

    Returns
    -------
    FiberedBarcode or list of FiberedBarcode

    Raises
    ------
    TypeError
        A presentation or a line of the wrong type, or a point or a direction
        that is not two numbers.
    ValueError
        A presentation the engine refuses (see ``bigraded_betti``), a point
        that is not finite, a direction that is negative, not finite or zero,
        or an angle outside 0 to 90 degrees.

    References
    ----------
    [1] Lesnick and Wright 2015: https://topolab.ai/tda/docs/references/#lesnick-and-wright-2015
    """
    p = presentation_args(presentation, "presentation")
    many, flat = lines_of(lines)
    with engine("fibered_barcode"):
        pairs, offsets = _native.presentation_slices(*p, flat)
    return barcodes_of(pairs, offsets, flat, many)


def _range_of(v: object, name: str) -> np.ndarray:
    if v is None:
        return np.zeros(0)
    if not _pair(v):
        raise TypeError(f"{name} must be [lo, hi], got {kind(v)}")
    lo = finite(v[0], f"{name}[0]")  # type: ignore[index]
    hi = finite(v[1], f"{name}[1]")  # type: ignore[index]
    if lo > hi:
        raise ValueError(f"{name} must have lo <= hi, got [{js_number(lo)}, {js_number(hi)}]")
    return np.array([lo, hi], dtype=np.float64)


def coarsen_presentation(
    presentation: Any,
    *,
    xbins: int = 0,
    ybins: int = 0,
    x_range: Union[tuple[float, float], Sequence[float], None] = None,
    y_range: Union[tuple[float, float], Sequence[float], None] = None,
) -> Presentation:
    """The minimal presentation of the module coarsened onto a grid, as
    RIVET coarsens with ``--xbins`` and ``--ybins``, over Z/2: ``xbins``
    values evenly spaced over ``x_range``, the last at its end (``lo + k (hi
    − lo) / xbins``, ``k = 1 … xbins``), the same for ``y``, and every grade
    rounded up to the grid. The coarsened module at a point is the module at
    the largest grid point below it, so fewer grades, fewer anchors and a
    smaller augmented arrangement, at the price of moving every interval's
    ends up to the grid.

    Parameters
    ----------
    presentation
        A ``Presentation``, or a mapping with its fields. Its ``degree`` is
        carried over (0 when it is not a number).
    xbins
        Bins on the first axis, a non-negative integer. 0 keeps the axis as
        it is, and so does an axis with at most this many distinct grades.
    ybins
        Bins on the second axis, as ``xbins``.
    x_range
        ``(lo, hi)`` covered by the bins of the first axis, finite with
        ``lo <= hi``; ``hi`` must be at least the largest first coordinate of
        the grades. Default: from the smallest to the largest one.
    y_range
        ``(lo, hi)`` covered by the bins of the second axis, as ``x_range``.

    Returns
    -------
    Presentation

    Raises
    ------
    TypeError
        A presentation of the wrong type, or a range that is not two numbers.
    ValueError
        A presentation the engine refuses (see ``bigraded_betti``), a range
        that is not finite, has ``lo > hi`` or ends below the largest grade,
        or a bin count out of range.

    References
    ----------
    [1] Lesnick and Wright 2015: https://topolab.ai/tda/docs/references/#lesnick-and-wright-2015
    """
    p = presentation_args(presentation, "presentation")
    xb = int_(xbins, "xbins", 0)
    yb = int_(ybins, "ybins", 0)
    xr = _range_of(x_range, "x_range")
    yr = _range_of(y_range, "y_range")
    given = field_of(presentation, "degree")
    degree = given if is_number(given) else 0
    with engine("coarsen_presentation"):
        raw = _native.presentation_coarsen(*p, xb, yb, xr, yr)
    return presentation_of(raw, degree)
