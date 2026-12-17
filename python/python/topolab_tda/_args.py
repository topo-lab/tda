"""The inputs the functions share: point clouds, distance matrices, grids
and complexes, after the checks of the npm package (internal)."""

from __future__ import annotations

from collections.abc import Mapping
from dataclasses import dataclass
from typing import Any, Optional, Sequence

import numpy as np

from . import _native
from ._check import (
    INT32_MAX,
    INT32_MIN,
    all_finite,
    engine,
    f64,
    field_of,
    integers,
    is_number,
    js_number,
    kind,
    no_nan,
    one_of,
    sized,
    u32,
)
from ._types import SCALES, Diagram, DistanceMatrix, PointCloud

# ---------------------------------------------------------------------------
# Point clouds
# ---------------------------------------------------------------------------


@dataclass
class Cloud:
    """A checked point cloud: ``coords`` float64 C order, ``n`` points of
    ``d`` coordinates."""

    coords: np.ndarray
    d: int
    n: int


def cloud(v: object, name: str) -> Cloud:
    """A point cloud with at least one point: a ``PointCloud`` or an
    ``(n, d)`` array."""
    if isinstance(v, PointCloud):
        coords = f64(v.coords, f"{name}.coords")
        d = u32(v.d, f"{name}.d", 1)
    else:
        if v is None or isinstance(v, (str, bytes, DistanceMatrix, Mapping)):
            raise TypeError(f"{name} must be a point cloud (an (n, d) array or a PointCloud), got {kind(v)}")
        try:
            a = np.asarray(v)
        except (TypeError, ValueError) as e:
            raise TypeError(f"{name} must be a point cloud (an (n, d) array or a PointCloud), got {kind(v)}") from e
        if a.ndim != 2 or a.dtype == np.bool_ or (a.dtype.kind not in "iuf" and a.size > 0):
            raise TypeError(f"{name} must be a point cloud (an (n, d) array or a PointCloud), got {kind(v)}")
        coords = np.ascontiguousarray(a.reshape(-1), dtype=np.float64)
        d = u32(a.shape[1], f"{name}.d", 1)
    if coords.size == 0 or coords.size % d != 0:
        raise ValueError(
            f"{name}.coords must hold a positive whole number of points of {d} coordinates, got length {coords.size}"
        )
    return Cloud(coords, d, coords.size // d)


def points(
    v: object,
    name: str,
    *,
    min: Optional[int] = None,
    dims: Optional[Sequence[int]] = None,
    squared_distances: bool = False,
) -> Cloud:
    """A point cloud whose coordinates are finite, with ``d`` among ``dims``
    and at least ``min`` points; with ``squared_distances``, no pair of
    points whose squared distance overflows (computed as the builders
    compute it)."""
    c = cloud(v, name)
    if dims is not None and c.d not in dims:
        raise ValueError(f"{name}.d must be {' or '.join(str(x) for x in dims)}, got {c.d}")
    if min is not None and c.n < min:
        raise ValueError(f"{name} must hold at least {min} points, got {c.n}")
    all_finite(c.coords, f"{name}.coords")
    if squared_distances:
        _squared_distances(c, name)
    return c


def _squared_distances(c: Cloud, name: str) -> None:
    """The npm package's ``squaredDistances``: the bounding box first, the
    pairs only when its squared diagonal overflows."""
    x = c.coords.reshape(c.n, c.d)
    bound = 0.0
    with np.errstate(over="ignore"):
        for col in range(c.d):
            extent = float(x[:, col].max()) - float(x[:, col].min())
            bound += extent * extent
        if bound != float("inf"):
            return
        for i in range(c.n - 1):
            diff = x[i + 1 :] - x[i]
            total = np.zeros(diff.shape[0])
            for col in range(c.d):
                total = total + diff[:, col] * diff[:, col]
            hit = np.isinf(total)
            if hit.any():
                j = i + 1 + int(np.argmax(hit))
                raise ValueError(
                    f"{name}.coords: the squared distance between points {i} and {j} overflows double precision; rescale the points"
                )


def distance_matrix(v: DistanceMatrix, name: str) -> tuple[np.ndarray, int]:
    """The distances (flat, float64) and the number of points, after the
    checks of the npm package."""
    d = f64(v.distances, f"{name}.distances")
    n = int(round(np.sqrt(d.size)))
    if d.size == 0 or n * n != d.size:
        raise ValueError(f"{name}.distances must hold n × n entries for a positive integer n, got length {d.size}")
    no_nan(d, f"{name}.distances")
    m = d.reshape(n, n)
    neg = ~(m >= 0)
    lower = np.tril(neg, -1)
    for mask in (lower, np.triu(neg)):
        hits = np.flatnonzero(mask)
        if hits.size:
            k = int(hits[0])
            i, j = divmod(k, n)
            raise ValueError(
                f"{name}.distances[{k}] (row {i}, column {j}) must be non-negative or Infinity, got {js_number(d[k])}"
            )
    return d, n


# ---------------------------------------------------------------------------
# Grids
# ---------------------------------------------------------------------------


def grid(v: object, name: str) -> tuple[np.ndarray, tuple[int, ...]]:
    """An image or a volume (any array of 1 to 16 axes, read in C order):
    its values, flat, and its shape."""
    try:
        a = np.asarray(v)
    except (TypeError, ValueError) as e:
        raise TypeError(f"{name} must be an array of numbers, got {kind(v)}") from e
    if a.dtype == np.bool_ or (a.dtype.kind not in "iuf" and a.size > 0):
        raise TypeError(f"{name} must be an array of numbers, got {kind(v)}")
    shape = tuple(int(s) for s in a.shape)
    if len(shape) == 0 or len(shape) > 16:
        raise ValueError(f"{name}.shape must have from 1 to 16 axes, got {len(shape)}")
    for i, s in enumerate(shape):
        u32(s, f"{name}.shape[{i}]", 1)
    values = np.ascontiguousarray(a.reshape(-1), dtype=np.float64)
    all_finite(values, f"{name}.values")
    return values, shape


def extents(shape: tuple[int, ...]) -> np.ndarray:
    """The extents, fastest axis first (the engine's order)."""
    return np.array(shape[::-1], dtype=np.uint32)


# ---------------------------------------------------------------------------
# Complexes
# ---------------------------------------------------------------------------


@dataclass
class ComplexArgs:
    vertices: np.ndarray
    offsets: np.ndarray
    filtrations: np.ndarray
    scale: str
    top: int

    def empty(self) -> bool:
        """The empty complex: no simplex, ``offsets`` ``[0]``."""
        return self.filtrations.size == 0 and self.offsets.size == 1 and self.offsets[0] == 0 and self.vertices.size == 0


def _numbers(raw: object, name: str) -> np.ndarray:
    try:
        a = np.asarray(raw)
    except (TypeError, ValueError) as e:
        raise TypeError(f"{name} must be an array of numbers, got {kind(raw)}") from e
    if a.ndim != 1:
        a = a.reshape(-1)
    if a.size and (a.dtype == np.bool_ or a.dtype.kind not in "iuf"):
        for j, x in enumerate(a.tolist()):
            if not is_number(x):
                raise TypeError(f"{name}[{j}] must be a number, got {kind(x)}")
        raise TypeError(f"{name} must be an array of numbers, got {kind(raw)}")
    return a


def complex_args(v: object, name: str) -> ComplexArgs:
    """A complex argument as the arrays the engine reads: ``int32``
    vertex ids, ``uint32`` offsets and float64 values, checked as the npm
    package checks plain arrays. The rest (CSR shape, closure,
    monotonicity, NaN) the engine checks, naming the simplex."""
    raw_v, raw_o, raw_f = (field_of(v, k) for k in ("vertices", "offsets", "filtrations"))
    if v is None or raw_v is None or raw_o is None or raw_f is None or isinstance(v, (str, bytes)):
        raise TypeError(
            f"{name} must be a complex with vertices, offsets and filtrations (a Complex, or arrays of numbers), got {kind(v)}"
        )
    vertices = integers(_numbers(raw_v, f"{name}.vertices"), f"{name}.vertices", INT32_MIN, INT32_MAX, np.int32)
    offsets = integers(_numbers(raw_o, f"{name}.offsets"), f"{name}.offsets", 0, 4294967295, np.uint32)
    filtrations = np.ascontiguousarray(_numbers(raw_f, f"{name}.filtrations"), dtype=np.float64)
    scale = field_of(v, "scale")
    scale = "value" if scale is None else one_of(scale, f"{name}.scale", SCALES)
    top = -1
    if offsets.size > 1:
        top = int((np.diff(offsets.astype(np.int64)) - 1).max())
    return ComplexArgs(vertices, offsets, filtrations, scale, top)


# ---------------------------------------------------------------------------
# Diagrams
# ---------------------------------------------------------------------------


def filter_pairs(flat: np.ndarray, min_persistence: float) -> np.ndarray:
    """The engine pairs ``[dimension, birth, death] * m`` without the finite
    pairs with ``death - birth <= min_persistence``, by the Rust core."""
    if not (min_persistence > 0):
        return flat
    return _native.filter_pairs(np.ascontiguousarray(flat, dtype=np.float64), min_persistence)


def split_pairs(flat: np.ndarray, top: int) -> tuple[np.ndarray, ...]:
    """The pairs ``[dimension, birth, death] * m`` as one ``(n, 2)`` array
    per dimension from 0 to ``top`` (or to the highest present), each in
    the engine's order."""
    rows = np.asarray(flat, dtype=np.float64).reshape(-1, 3)
    dims = rows[:, 0].astype(np.int64)
    count = max(top + 1, int(dims.max()) + 1 if dims.size else 0, 0)
    return tuple(np.ascontiguousarray(rows[dims == k, 1:3]) for k in range(count))


def diagram_of(flat: np.ndarray, top: int, scale: str, coeff: int, min_persistence: float = 0.0) -> Diagram:
    return Diagram(pairs=split_pairs(filter_pairs(flat, min_persistence), top), scale=scale, coeff=coeff)  # type: ignore[arg-type]


def pairs_array(v: object, name: str) -> np.ndarray:
    """One dimension's pairs, an ``(n, 2)`` array or a flat ``[birth, death,
    …]`` array, as flat float64."""
    try:
        a = np.asarray(v)
    except (TypeError, ValueError) as e:
        raise TypeError(f"{name} must be an array of numbers, got {kind(v)}") from e
    if a.ndim == 2 and a.shape[1] != 2:
        raise ValueError(f"{name} must be an (n, 2) array of (birth, death) pairs, got shape {a.shape}")
    if a.ndim > 2 or a.ndim == 0:
        raise TypeError(f"{name} must be an (n, 2) array of (birth, death) pairs, got {kind(v)}")
    return f64(a.reshape(-1), name)


def engine_call(fn: str, f: Any, *args: Any) -> Any:
    with engine(fn):
        return f(*args)
