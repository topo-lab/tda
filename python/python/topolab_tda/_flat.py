"""Object forms of array results, built on request, and point clouds from
rows (internal module; the package root re-exports the API). Pure Python:
none of these calls the engine."""

from __future__ import annotations

import math
from collections.abc import Sequence
from typing import Any, Union, overload

import numpy as np

from ._args import complex_args
from ._check import INT32_MAX, INT32_MIN, is_number, js_number, kind, one_of
from ._types import (
    SCALES,
    Complex,
    PointCloud,
    RipsRepresentative,
    RipsRepresentatives,
    Scale,
    Simplex,
    VolumeOptimalCycle,
    VolumeOptimalCycles,
)


def _rowlike(v: object) -> bool:
    return not isinstance(v, (str, bytes)) and hasattr(v, "__len__") and hasattr(v, "__getitem__")


def point_cloud(rows: Any) -> PointCloud:
    """A point cloud from one sequence of coordinates per point.

    Every row must have the same positive length ``d`` and every coordinate
    must be a number. An ``(n, d)`` array is read row by row.

    Parameters
    ----------
    rows
        The points, one row of ``d`` coordinates each.

    Returns
    -------
    PointCloud
        ``coords`` (float64, ``n * d`` values, row-major) and ``d``.

    Raises
    ------
    TypeError
        A row that is not a sequence, or a coordinate that is not a number.
    ValueError
        No row, an empty first row, or rows of different lengths.
    """
    if isinstance(rows, np.ndarray) and rows.ndim == 2 and rows.dtype.kind in "iuf":
        if rows.shape[0] == 0:
            raise ValueError("rows must hold at least one point")
        if rows.shape[1] == 0:
            raise ValueError("rows[0] must have at least one coordinate")
        return PointCloud(coords=np.ascontiguousarray(rows.reshape(-1), dtype=np.float64), d=int(rows.shape[1]))
    if not _rowlike(rows):
        raise TypeError(f"rows must be a sequence of rows, got {kind(rows)}")
    if len(rows) == 0:
        raise ValueError("rows must hold at least one point")
    first = rows[0]
    if not _rowlike(first):
        raise TypeError(f"rows[0] must be a sequence of numbers, got {kind(first)}")
    d = len(first)
    if d == 0:
        raise ValueError("rows[0] must have at least one coordinate")
    coords = np.empty(len(rows) * d, dtype=np.float64)
    for i in range(len(rows)):
        row = rows[i]
        if not _rowlike(row):
            raise TypeError(f"rows[{i}] must be a sequence of numbers, got {kind(row)}")
        if len(row) != d:
            raise ValueError(f"rows[{i}] has {len(row)} coordinates, rows[0] has {d}")
        for c in range(d):
            x = row[c]
            if not is_number(x):
                raise TypeError(f"rows[{i}][{c}] must be a number, got {kind(x)}")
            coords[i * d + c] = x
    return PointCloud(coords=coords, d=d)


@overload
def materialize(input: RipsRepresentatives) -> list[RipsRepresentative]: ...
@overload
def materialize(input: VolumeOptimalCycles) -> list[VolumeOptimalCycle]: ...
@overload
def materialize(input: Any) -> list[Simplex]: ...


def materialize(
    input: Any,
) -> Union[list[Simplex], list[VolumeOptimalCycle], list[RipsRepresentative]]:
    """Objects from array results, for drawing small results.

    A complex becomes a list of ``Simplex`` (same order, same vertex
    order); ``VolumeOptimalCycles`` a list of ``VolumeOptimalCycle``;
    ``RipsRepresentatives`` a list of ``RipsRepresentative``.

    Parameters
    ----------
    input
        A complex (checked as ``persistence`` checks it: offsets must frame
        the vertices; closure and monotonicity are not checked), volume-
        optimal cycles or Rips representatives.

    Returns
    -------
    list

    Raises
    ------
    TypeError
        Anything else.
    ValueError
        Offsets that do not frame the vertices, or an empty simplex.
    """
    if isinstance(input, RipsRepresentatives):
        r = input
        out_r = []
        vertices = np.asarray(r.vertices).tolist()
        for i in range(len(r.pair_index)):
            dim = int(r.dims[i])
            simplices = []
            coefficients = []
            at = int(r.vertex_offsets[i])
            for s in range(int(r.simplex_offsets[i]), int(r.simplex_offsets[i + 1])):
                simplices.append(tuple(vertices[at : at + dim + 1]))
                at += dim + 1
                coefficients.append(int(r.coefficients[s]))
            touched = sorted(set(vertices[int(r.vertex_offsets[i]) : int(r.vertex_offsets[i + 1])]))
            out_r.append(
                RipsRepresentative(
                    dim=dim,
                    pair_index=int(r.pair_index[i]),
                    birth=float(r.births[i]),
                    death=float(r.deaths[i]),
                    simplices=tuple(simplices),
                    coefficients=tuple(coefficients),
                    vertices=tuple(touched),
                )
            )
        return out_r
    if isinstance(input, VolumeOptimalCycles):
        c = input
        out_c = []
        for k in range(len(c.births)):
            out_c.append(
                VolumeOptimalCycle(
                    dim=c.dim,
                    birth=float(c.births[k]),
                    death=float(c.deaths[k]),
                    cycle_vertices=tuple(c.cycle_vertices[c.cycle_vertex_offsets[k] : c.cycle_vertex_offsets[k + 1]].tolist()),
                    cycle_simplices=tuple(
                        tuple(row) for row in c.boundary_vertices[c.boundary_offsets[k] : c.boundary_offsets[k + 1]].tolist()
                    ),
                    volume_simplices=tuple(
                        tuple(row) for row in c.volume_vertices[c.volume_offsets[k] : c.volume_offsets[k + 1]].tolist()
                    ),
                    found=bool(c.found[k] == 1),
                )
            )
        return out_c
    try:
        a = complex_args(input, "complex")
    except TypeError:
        raise TypeError(
            f"materialize takes a complex, volume-optimal cycles or Rips representatives, got {kind(input)}"
        ) from None
    n = a.filtrations.size
    o = a.offsets.astype(np.int64)
    if o.size != n + 1 or o[0] != 0 or o[n] != a.vertices.size:
        raise ValueError(
            f"invalid input: offsets must have length n + 1 = {n + 1} (one per value, plus one), start at 0 and end at vertices.length = {a.vertices.size}"
        )
    steps = np.diff(o)
    if (steps <= 0).any():
        i = int(np.argmax(steps <= 0))
        if steps[i] < 0:
            raise ValueError(
                f"invalid input: offsets must be non-decreasing; offsets[{i + 1}] = {o[i + 1]} < offsets[{i}] = {o[i]}"
            )
        raise ValueError(f"invalid input: simplex {i} is empty")
    vs = a.vertices.tolist()
    fs = a.filtrations.tolist()
    ol = o.tolist()
    return [Simplex(vertices=tuple(vs[ol[i] : ol[i + 1]]), filtration=fs[i]) for i in range(n)]


def flatten(simplices: Sequence[Any], scale: Scale = "value") -> Complex:
    """A list of simplices as a ``Complex``: the inverse of ``materialize`` on
    a complex, for handing object lists to the functions that take a
    complex.

    The order of the simplices is kept and each simplex's vertices are
    sorted. Vertex ids must be integers that fit 32 bits, distinct within a
    simplex, and values numbers; anything else is refused rather than
    truncated.

    Parameters
    ----------
    simplices
        ``Simplex`` objects, or ``(vertices, filtration)`` pairs.
    scale
        The scale of the result.

    Returns
    -------
    Complex

    Raises
    ------
    TypeError
        A simplex without vertices or a filtration, or an entry that is not
        a number.
    ValueError
        A vertex id that is not a 32-bit integer, or a vertex listed twice in
        one simplex.
    """
    one_of(scale, "scale", SCALES)
    if isinstance(simplices, (str, bytes)) or not isinstance(simplices, (Sequence, np.ndarray)):
        raise TypeError(f"simplices must be a sequence of simplices, got {kind(simplices)}")
    offsets = np.zeros(len(simplices) + 1, dtype=np.uint32)
    rows: list[list[int]] = []
    values = np.zeros(len(simplices), dtype=np.float64)
    for i, s in enumerate(simplices):
        if isinstance(s, Simplex):
            verts, value = s.vertices, s.filtration
        elif isinstance(s, (tuple, list)) and len(s) == 2:
            verts, value = s
        else:
            raise TypeError(f"simplices[{i}] must be a Simplex or a (vertices, filtration) pair, got {kind(s)}")
        if isinstance(verts, (str, bytes)) or not isinstance(verts, (Sequence, np.ndarray)):
            raise TypeError(f"simplices[{i}].vertices must be a sequence of vertex ids, got {kind(verts)}")
        if not is_number(value):
            raise TypeError(f"simplices[{i}].filtration must be a number, got {kind(value)}")
        row = []
        for j, v in enumerate(list(verts)):
            if not is_number(v):
                raise TypeError(f"simplices[{i}].vertices[{j}] must be a number, got {kind(v)}")
            whole = isinstance(v, (int, np.integer)) or (math.isfinite(float(v)) and float(v) == math.floor(float(v)))
            if not whole or not (INT32_MIN <= v <= INT32_MAX):
                raise ValueError(f"simplices[{i}].vertices[{j}] must be an integer from {INT32_MIN} to {INT32_MAX}, got {js_number(v)}")
            row.append(int(v))
        rows.append(row)
        values[i] = value
        offsets[i + 1] = offsets[i] + len(row)
    vertices = np.zeros(int(offsets[-1]), dtype=np.int32)
    for i, row in enumerate(rows):
        row.sort()
        for j in range(1, len(row)):
            if row[j] == row[j - 1]:
                raise ValueError(
                    f"simplices[{i}].vertices lists the vertex {row[j]} twice; a simplex is a set of distinct vertices"
                )
        vertices[offsets[i] : offsets[i + 1]] = row
    return Complex(vertices=vertices, offsets=offsets, filtrations=values, scale=scale)
