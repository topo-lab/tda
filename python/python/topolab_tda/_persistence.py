"""Persistence of a complex the caller holds, of Rips filtrations, of
images, of zigzags, and the volume-optimal cycles of a complex (internal
module; the package root re-exports the API)."""

from __future__ import annotations

import math
from collections.abc import Sequence
from typing import Any, Literal, Optional, Union

import numpy as np

from . import _native
from ._args import complex_args, diagram_of, distance_matrix, extents, grid, split_pairs
from ._args import points as check_points
from ._check import (
    INT32_MAX,
    INT32_MIN,
    coeff as check_coeff,
    engine,
    finite,
    int_,
    is_number,
    kind,
    min_persistence as check_min_persistence,
    non_negative,
    num,
    one_of,
)
from ._types import (
    Diagram,
    DistanceMatrix,
    InsertOp,
    PackedZigzag,
    RemoveOp,
    RipsPersistence,
    RipsRepresentatives,
    VolumeOptimalCycles,
    ZigzagOp,
    ZigzagPersistence,
)

REFS = "https://topolab.ai/tda/docs/references/"


def persistence(complex: Any, *, coeff: int = 2, min_persistence: float = 0) -> Diagram:
    """The persistence diagram of a filtered simplicial complex.

    The complex is one a builder returned, or one the caller builds: any
    object or mapping with ``vertices``, ``offsets`` and ``filtrations``
    (``scale`` is read when present, ``'value'`` otherwise). It must be
    closed (every face of every simplex listed, its vertices included) and
    monotone (no face valued above a coface); no simplex may be listed
    twice or list a vertex twice, and no value may be NaN (``inf``,
    ``-inf`` and ``-0.0`` are fine). Vertex ids are any 32-bit integers;
    vertex order within a simplex and simplex order do not matter.

    The Rust core puts the simplices in the documented order and its
    reducer computes the pairs over Z/``coeff`` in every dimension up to the
    complex's top one (an empty complex has an empty diagram). Within a
    dimension the finite pairs come in the order of their death simplex,
    then the essential classes in the order of their birth simplex.

    Parameters
    ----------
    complex
        The complex: ``vertices`` (32-bit integer ids), ``offsets`` (CSR,
        ``count + 1`` entries) and ``filtrations`` (one value per simplex).
    coeff
        The prime ``p`` of the coefficient field Z/p, from 2 to 2^31 − 1.
    min_persistence
        Leave out the finite pairs with ``death - birth <= min_persistence``;
        essential pairs are always kept. A finite number ``>= 0``.

    Returns
    -------
    Diagram
        ``pairs[k]`` for every dimension up to the complex's top one, on the
        complex's ``scale``.

    Raises
    ------
    TypeError
        A complex without the three arrays, or entries that are not numbers.
    ValueError
        A complex that is not closed or not monotone, a duplicate simplex or
        vertex, a NaN value, an offset that does not frame the vertices, or
        an option out of range; the message names the simplex or option.
    """
    c = complex_args(complex, "complex")
    p = check_coeff(coeff)
    mp = check_min_persistence(min_persistence)
    if c.empty():
        return diagram_of(np.zeros(0), c.top, c.scale, p)
    with engine("persistence"):
        flat = _native.persistence(c.vertices, c.offsets, c.filtrations, p)
        return diagram_of(flat, c.top, c.scale, p, mp)


# ---------------------------------------------------------------------------
# Rips
# ---------------------------------------------------------------------------


def _representative_request(v: object, max_dim: int) -> Optional[tuple[str, int]]:
    """The kind and the dimension bit mask of a representatives request."""
    if v is None or v is False:
        return None
    if v is True:
        o: dict[str, Any] = {}
    elif isinstance(v, dict):
        for key in v:
            if key not in ("kind", "dims"):
                raise TypeError(f'rips_persistence: unknown option "representatives.{key}"')
        o = v
    else:
        raise TypeError(f"representatives must be a bool or a dict with kind and dims, got {kind(v)}")
    k = "cycles" if o.get("kind") is None else one_of(o["kind"], "representatives.kind", ("cycles", "cocycles"))
    dims = o.get("dims")
    if dims is None:
        mask = (1 << (max_dim + 1)) - 1
    else:
        if isinstance(dims, (str, bytes)) or not isinstance(dims, (Sequence, np.ndarray)):
            raise TypeError(f"representatives.dims must be a sequence of integers, got {kind(dims)}")
        mask = 0
        for i, d in enumerate(list(dims)):
            mask |= 1 << int_(d, f"representatives.dims[{i}]", 0, max_dim)
    return k, mask


def _representatives_of(raw: dict[str, Any], kind_: str) -> tuple[np.ndarray, RipsRepresentatives]:
    flat = raw["pairs"]
    rows = flat.reshape(-1, 3)
    dims_all = rows[:, 0].astype(np.int64)
    within = np.zeros(rows.shape[0], dtype=np.uint32)
    seen: dict[int, int] = {}
    for p, k in enumerate(dims_all.tolist()):
        within[p] = seen.get(k, 0)
        seen[k] = within[p] + 1
    index = raw["pair_index"].astype(np.int64)
    reps = RipsRepresentatives(
        kind=kind_,  # type: ignore[arg-type]
        dims=rows[index, 0].astype(np.uint8),
        pair_index=within[index].astype(np.uint32),
        births=np.ascontiguousarray(rows[index, 1]),
        deaths=np.ascontiguousarray(rows[index, 2]),
        simplex_offsets=raw["simplex_offsets"],
        vertex_offsets=raw["vertex_offsets"],
        vertices=raw["vertices"],
        coefficients=raw["coefficients"],
    )
    return flat, reps


def rips_persistence(
    points: Any,
    *,
    max_dim: int = 1,
    max_edge_length: float = math.inf,
    coeff: int = 2,
    representatives: Union[bool, dict[str, Any]] = False,
    min_persistence: float = 0,
) -> RipsPersistence:
    """The Vietoris–Rips persistence diagram of a point cloud or a distance
    matrix, H₀ up to dimension ``max_dim``.

    Computed by the Rust core without building the complex: persistent
    cohomology with clearing, implicit coboundaries and apparent pairs,
    after Ripser [1], with an edge collapse before H₂ and up. Distances
    are computed in double precision in GUDHI's order, so the diagram is
    GUDHI's, value for value, on dimensions 0 to ``max_dim``. A distance
    matrix is read in its strict lower triangle; ``inf`` entries are absent
    edges and no entry may be NaN or negative. Within a dimension the pairs
    come in the engine's order. The Rips key holds the colex index of a
    simplex's vertices off its longest edge in 32 bits, so C(n, ``max_dim``)
    must be below 2^32 for n points (at most 2,954 points at ``max_dim`` 3,
    52 at 9); a larger input is refused.

    With ``representatives``, the pairs (the same multiset; the order within
    a dimension may differ) come with a representative cycle or cocycle
    each, computed on the uncollapsed filtration; past a working column of
    256 MiB, cocycles are refused and cycles are computed on the collapsed
    filtration instead.

    Parameters
    ----------
    points
        A point cloud (an ``(n, d)`` array or a ``PointCloud``) or a
        ``DistanceMatrix``.
    max_dim
        The highest homology dimension, an integer from 0 to 9.
    max_edge_length
        Keep the simplices of diameter ``<= max_edge_length``, non-negative.
        The default ``inf`` cuts the filtration at the enclosing radius, past
        which every Rips complex is a cone, so no pair is lost.
    coeff
        The prime ``p`` of the coefficient field Z/p, from 2 to 2^31 − 1.
    representatives
        ``True`` for a representative cycle of every finite pair, or a dict
        with ``kind`` (``'cycles'``, default, or ``'cocycles'``: for every
        pair, essential ones included, the reduction column of the
        cohomology pass, as ripser.py's ``do_cocycles``) and ``dims`` (the
        homology dimensions to return representatives for; default every
        dimension up to ``max_dim``). The representatives of the pairs
        ``min_persistence`` leaves out are left out too.
    min_persistence
        Leave out the finite pairs with ``death - birth <= min_persistence``;
        essential pairs are always kept. A finite number ``>= 0``.

    Returns
    -------
    RipsPersistence
        The diagram on the ``'edge_length'`` scale, with ``representatives``
        when asked for.

    Raises
    ------
    TypeError
        An input that is neither a point cloud nor a distance matrix.
    ValueError
        Non-finite coordinates, two points whose squared distance overflows
        (rescale them), a negative or NaN distance, an option out of range,
        or an input over a size limit (the message starts with
        ``input too large:``).

    References
    ----------
    [1] Bauer 2021: https://topolab.ai/tda/docs/references/#bauer-2021
    """
    matrix = isinstance(points, DistanceMatrix)
    if matrix:
        data, n = distance_matrix(points, "points")
        head: tuple[Any, int] = (data, n)
    else:
        c = check_points(points, "points", squared_distances=True)
        head = (c.coords, c.d)
    md = int_(max_dim, "max_dim", 0, 9)
    cutoff = non_negative(max_edge_length, "max_edge_length")
    p = check_coeff(coeff)
    request = _representative_request(representatives, md)
    mp = check_min_persistence(min_persistence)
    with engine("rips_persistence"):
        if request is None:
            f = _native.rips_persistence_from_matrix if matrix else _native.rips_persistence
            flat = f(*head, md, cutoff, p)
            d = diagram_of(flat, md, "edge_length", p, mp)
            return RipsPersistence(pairs=d.pairs, scale="edge_length", coeff=p)
        kind_code = 1 if request[0] == "cocycles" else 0
        f = _native.rips_representatives_from_matrix if matrix else _native.rips_representatives
        raw = f(*head, md, cutoff, p, kind_code, request[1], mp)
    flat, reps = _representatives_of(raw, request[0])
    return RipsPersistence(pairs=split_pairs(flat, md), scale="edge_length", coeff=p, representatives=reps)


# ---------------------------------------------------------------------------
# Cubical
# ---------------------------------------------------------------------------


def cubical_persistence(
    image: Any,
    *,
    construction: Literal["T", "V"] = "T",
    coeff: int = 2,
    min_persistence: float = 0,
) -> Diagram:
    """The sublevel-set persistence diagram of an image or a volume, homology
    up to the number of axes.

    2-D and 3-D grids run the Rust core's union-find with Alexander duality
    (H₁ of volumes by a cohomology reduction over Z/``coeff``); other grids,
    up to 16 axes, run the reducer over their cells. The T diagram is
    GUDHI's bitmap complex's in every case, up to the sign of a zero on
    input holding both -0 and +0; within a dimension the pairs come in the
    engine's order. In 2-D the field does not change the diagram.

    Parameters
    ----------
    image
        The values, an array of 1 to 16 axes in NumPy's order (a
        ``height × width`` image is ``shape (height, width)``), all finite.
    construction
        ``'T'``: each value sits on a top-dimensional cell (pixel, voxel)
        and every lower cell enters at the smallest value among the top
        cells containing it. ``'V'`` (2-D only): each value sits on a vertex
        and every cell enters at the largest value among its vertices. The
        names of [1].
    coeff
        The prime ``p`` of the coefficient field Z/p, from 2 to 2^31 − 1.
    min_persistence
        Leave out the finite pairs with ``death - birth <= min_persistence``.

    Returns
    -------
    Diagram
        On the ``'value'`` scale.

    Raises
    ------
    ValueError
        A value that is not finite, more than 16 axes, ``'V'`` on a grid
        that is not 2-D, or an option out of range.

    References
    ----------
    [1] Garin et al. 2020: https://topolab.ai/tda/docs/references/#garin-et-al-2020
    """
    values, shape = grid(image, "image")
    cons = one_of(construction, "construction", ("T", "V"))
    p = check_coeff(coeff)
    mp = check_min_persistence(min_persistence)
    top = len(shape)
    if cons == "V":
        if len(shape) != 2:
            raise ValueError(f"construction 'V' takes a 2-D image (image.shape of length 2), got {len(shape)} axes")
        with engine("cubical_persistence"):
            flat = _native.cubical_vertex_persistence(values, shape[1], shape[0])
            return diagram_of(flat, top, "value", p, mp)
    with engine("cubical_persistence"):
        flat = _native.cubical_persistence(extents(shape), values, p)
        return diagram_of(flat, top, "value", p, mp)


# ---------------------------------------------------------------------------
# Zigzag
# ---------------------------------------------------------------------------

#: The npm package's limit on the extra packed copy of object operations.
ZIGZAG_OBJECT_CONVERSION_BUDGET = 1_073_741_824


def insert_op(cell: int, boundary: Sequence[int], dim: int, value: Optional[float] = None) -> InsertOp:
    """Insert cell ``cell`` of dimension ``dim`` with faces ``boundary`` (the
    ids of its faces one dimension down, empty for a vertex), at ``value``
    if given."""
    return InsertOp(cell=cell, boundary=tuple(boundary), dim=dim, value=value)


def remove_op(cell: int, value: Optional[float] = None) -> RemoveOp:
    """Remove cell ``cell``, at ``value`` if given."""
    return RemoveOp(cell=cell, value=value)


def _int_field(v: object, name: str, lo: int, hi: int) -> int:
    if not (is_number(v) and float(v) == math.floor(float(v)) and lo <= v <= hi):  # type: ignore[arg-type, operator]
        int_(v, name, lo, hi)
    return int(v)  # type: ignore[call-overload]


def _packed_ops(ops: Sequence[Any]) -> tuple[np.ndarray, bool, int]:
    count = len(ops)
    if count * 5 * 8 > ZIGZAG_OBJECT_CONVERSION_BUDGET:
        raise MemoryError(
            f"zigzag_persistence: input too large while building packed records; at least {count * 40} bytes requested "
            f"by {count} operations, above the {ZIGZAG_OBJECT_CONVERSION_BUDGET} byte object-conversion budget. "
            "Pass a PackedZigzag to avoid the extra copy."
        )
    if count == 0:
        raise ValueError("ops must hold at least one operation")
    top = -1
    valued = 0
    length = 0
    for i, op in enumerate(ops):
        if isinstance(op, InsertOp):
            t = "insert"
        elif isinstance(op, RemoveOp):
            t = "remove"
        else:
            raise TypeError(f"ops[{i}] must be an operation (insert_op or remove_op), got {kind(op)}")
        _int_field(op.cell, f"ops[{i}].cell", INT32_MIN, INT32_MAX)
        if op.value is not None:
            num(op.value, f"ops[{i}].value")
            valued += 1
        if t == "insert":
            for j, b in enumerate(op.boundary):  # type: ignore[union-attr]
                _int_field(b, f"ops[{i}].boundary[{j}]", INT32_MIN, INT32_MAX)
            _int_field(op.dim, f"ops[{i}].dim", 0, INT32_MAX)  # type: ignore[union-attr]
            top = max(top, int(op.dim))  # type: ignore[union-attr]
            length += 5 + len(op.boundary)  # type: ignore[union-attr]
        else:
            length += 5
    if valued not in (0, count):
        missing = next(i for i, op in enumerate(ops) if op.value is None)
        raise ValueError(f"ops[{missing}].value is missing: give every operation a value, or none")
    records = np.empty(length, dtype=np.float64)
    at = 0
    for op in ops:
        ins = isinstance(op, InsertOp)
        boundary = op.boundary if ins else ()
        records[at : at + 5] = (0 if ins else 1, op.cell, op.dim if ins else 0, 0 if op.value is None else op.value, len(boundary))
        records[at + 5 : at + 5 + len(boundary)] = boundary
        at += 5 + len(boundary)
    return records, valued == count, top


def zigzag_persistence(ops: Union[Sequence[ZigzagOp], PackedZigzag], *, min_persistence: float = 0) -> ZigzagPersistence:
    """Zigzag persistence of a sequence of insertions and removals of cells,
    by the FastZigzag conversion [1].

    The zigzag becomes one ordinary filtration of the cone over a
    non-repetitive copy of it, reduced over Z/2 and read back as zigzag
    intervals. Homology up to the highest cell dimension; Z/2 only; no
    representatives.

    The operations must describe a zigzag of cell complexes: every face of
    an inserted cell is in the complex at that moment and has one dimension
    less; a vertex has no face, an edge two; the faces of a cell of
    dimension 2 or more form a cycle; a cell is not inserted while it is in
    the complex, nor removed while it is not or while a coface of it is.
    When the operations have values, the values must be monotone (all
    non-decreasing or all non-increasing) and not NaN; either every
    operation has a value or none has.

    Parameters
    ----------
    ops
        A sequence of ``insert_op`` and ``remove_op`` operations, or a
        ``PackedZigzag``.
    min_persistence
        Leave out the finite bars with ``death - birth <= min_persistence``,
        in the units the bars are reported in: on the values when every
        operation has one (``index_pairs`` then keeps every bar), otherwise
        in operations (a bar is at least one operation long, so 1 leaves out
        the bars that last one operation). A finite number ``>= 0``.

    Returns
    -------
    ZigzagPersistence
        ``index_pairs``, and ``pairs`` when every operation has a value: on
        non-increasing values the two endpoints are swapped so that birth
        <= death, and a bar between two operations of one value is left
        out.

    Raises
    ------
    TypeError
        An entry that is not an operation.
    ValueError
        Operations that do not describe a zigzag of cell complexes (the
        message names the operation), values that are not monotone, or a
        value missing from some operations only.
    MemoryError
        Over 26,843,545 operation objects: their packed copy would pass the
        1 GiB conversion budget; pass a ``PackedZigzag``.

    References
    ----------
    [1] Dey and Hou 2022: https://topolab.ai/tda/docs/references/#dey-and-hou-2022
    """
    if isinstance(ops, PackedZigzag):
        records = np.asarray(ops.records)
        if records.dtype != np.float64 or records.ndim != 1:
            raise TypeError(f"ops.records must be a one-dimensional float64 array, got {kind(ops.records)}")
        records = np.ascontiguousarray(records)
        if not isinstance(ops.with_values, (bool, np.bool_)):
            raise TypeError("with_values must be a bool")
        with_values = bool(ops.with_values)
        if records.size == 0:
            raise ValueError("ops.records must hold at least one operation")
        top = -1
        at = 0
        size = records.size
        while at < size:
            if size - at < 5:
                raise ValueError("truncated zigzag record header")
            count = records[at + 4]
            if not (math.isfinite(count) and count == math.floor(count) and 0 <= count <= size - at - 5):
                raise ValueError("invalid zigzag boundary length")
            if records[at] == 0:
                top = max(top, records[at + 2])  # type: ignore[call-overload]
            at += 5 + int(count)
    elif isinstance(ops, (str, bytes)) or not isinstance(ops, Sequence):
        raise TypeError(f"ops must be a sequence of operations or a PackedZigzag, got {kind(ops)}")
    else:
        records, with_values, top = _packed_ops(ops)
    mp = check_min_persistence(min_persistence)
    with engine("zigzag_persistence"):
        indices, values = _native.zigzag_persistence(records, with_values)
        indices[2::3][indices[2::3] == -1] = math.inf
        index_pairs = diagram_of(indices, int(top), "value", 2, 0 if with_values else mp).pairs
        pairs = diagram_of(values, int(top), "value", 2, mp).pairs if with_values else None
    return ZigzagPersistence(index_pairs=index_pairs, pairs=pairs)


# ---------------------------------------------------------------------------
# Volume-optimal cycles
# ---------------------------------------------------------------------------


def _cycles_of(out: np.ndarray, dim: int) -> VolumeOptimalCycles:
    count, volume_rows, boundary_rows, cycle_length = (int(x) for x in out[:4])
    at = 4

    def take(length: int) -> np.ndarray:
        nonlocal at
        part = out[at : at + length]
        at += length
        return part

    births = np.ascontiguousarray(take(count))
    deaths = np.ascontiguousarray(take(count))
    found = take(count).astype(np.uint8)
    volume_offsets = take(count + 1).astype(np.uint32)
    volume_vertices = take(volume_rows * (dim + 2)).astype(np.int32).reshape(volume_rows, dim + 2)
    boundary_offsets = take(count + 1).astype(np.uint32)
    boundary_vertices = take(boundary_rows * (dim + 1)).astype(np.int32).reshape(boundary_rows, dim + 1)
    cycle_vertex_offsets = take(count + 1).astype(np.uint32)
    cycle_vertices = take(cycle_length).astype(np.int32)
    return VolumeOptimalCycles(
        dim=dim,
        births=births,
        deaths=deaths,
        found=found,
        volume_offsets=volume_offsets,
        volume_vertices=volume_vertices,
        boundary_offsets=boundary_offsets,
        boundary_vertices=boundary_vertices,
        cycle_vertex_offsets=cycle_vertex_offsets,
        cycle_vertices=cycle_vertices,
    )


def volume_optimal_cycles(
    complex: Any,
    *,
    dim: int,
    pair: Optional[tuple[float, float]] = None,
    min_persistence: float = 0,
) -> VolumeOptimalCycles:
    """Experimental: volume-optimal cycles in dimension ``dim``, by the
    merge-tree / Alexander-duality method of [1], §5.

    Meaningful for triangulations of convex domains in R^(dim + 1), such as
    alpha complexes. With ``pair``, the cycle of that one finite pair (or
    the pair echoed with ``found[0] == 0``); without, every finite pair's
    (longer than ``min_persistence``), sorted by birth then death. The
    engine orders and checks the complex itself (closed, values
    non-decreasing from face to coface; a simplex's vertices in any order,
    none listed twice). The general L1 problem and stable volumes are not
    implemented.

    Parameters
    ----------
    complex
        The complex, as ``persistence`` takes it.
    dim
        The homology dimension ``n - 1`` of a triangulation of a convex
        domain in Rⁿ, a non-negative integer.
    pair
        One finite pair ``(birth, death)``: find its cycle only.
    min_persistence
        Without ``pair``, leave out the pairs with ``death - birth <=
        min_persistence`` and their cycles.

    Returns
    -------
    VolumeOptimalCycles

    Raises
    ------
    ValueError
        A complex the engine refuses, an empty complex with ``pair``, or an
        option out of range.

    References
    ----------
    [1] Obayashi 2018: https://topolab.ai/tda/docs/references/#obayashi-2018
    """
    c = complex_args(complex, "complex")
    d = int_(dim, "dim", 0, 0x7FFFFFFE)
    single: Optional[tuple[float, float]] = None
    if pair is not None:
        if isinstance(pair, (str, bytes)) or not isinstance(pair, (Sequence, np.ndarray)) or len(pair) != 2:
            raise TypeError(f"pair must be (birth, death), got {kind(pair)}")
        single = (finite(pair[0], "pair[0]"), finite(pair[1], "pair[1]"))
    mp = check_min_persistence(min_persistence)
    if c.empty() and single is None:
        return _cycles_of(np.zeros(7), d)
    if c.empty():
        raise ValueError("complex must hold at least one simplex to find the cycle of a pair")
    birth, death = single if single is not None else (0.0, 0.0)
    with engine("volume_optimal_cycles"):
        out = _native.volume_optimal_cycles(
            c.vertices, c.offsets, c.filtrations, d + 1, single is not None, birth, death, mp
        )
    return _cycles_of(out, d)
