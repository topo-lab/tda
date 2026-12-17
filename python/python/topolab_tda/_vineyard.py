"""Persistence vineyards: the classes of a filtered complex followed through
a homotopy of its values (internal module; the package root re-exports the
API)."""

from __future__ import annotations

import math
from collections.abc import Mapping, Sequence
from typing import Any, Optional

import numpy as np

from . import _native
from ._args import complex_args, extents, grid
from ._args import points as check_points
from ._check import (
    coeff as check_coeff,
    engine,
    f64,
    fill_doc,
    int_,
    js_number,
    kind,
    min_persistence as check_min_persistence,
    non_negative,
)
from ._types import Complex, CubicalVineyard, RipsVineyard, Vineyard, VineyardRepresentatives

_EMPTY_F64 = np.zeros(0, dtype=np.float64)
_EMPTY_U32 = np.zeros(0, dtype=np.uint32)


def _rep_request(v: object, fn: str, max_time: int, max_dim: int) -> tuple[bool, np.ndarray, bool, np.ndarray]:
    """``(with_reps, times, filter_dims, dims)`` of a ``representatives``
    option, checked against ``[0, max_time]`` and ``0 .. max_dim``."""
    if v is None:
        return False, _EMPTY_F64, False, _EMPTY_U32
    if not isinstance(v, Mapping):
        raise TypeError(f"representatives must be a dict with times and dims, got {kind(v)}")
    for key in v:
        if key not in ("times", "dims"):
            raise TypeError(f'{fn}: unknown option "representatives.{key}"')
    if v.get("times") is None:
        raise TypeError("representatives.times must be an array of numbers, got None")
    times = f64(v["times"], "representatives.times")
    bad = ~(np.isfinite(times) & (times >= 0) & (times <= max_time))
    if bad.any():
        i = int(np.argmax(bad))
        raise ValueError(f"representatives.times[{i}] must be between 0 and {max_time}, got {js_number(times[i])}")
    dims = v.get("dims")
    if dims is None:
        return True, times, False, _EMPTY_U32
    if isinstance(dims, (str, bytes)) or not isinstance(dims, (Sequence, np.ndarray)):
        raise TypeError(f"representatives.dims must be a sequence of integers, got {kind(dims)}")
    out = np.array([int_(d, f"representatives.dims[{i}]", 0, max_dim) for i, d in enumerate(list(dims))], dtype=np.uint32)
    return True, times, True, out


def _reps_of(raw: Optional[dict[str, Any]]) -> Optional[VineyardRepresentatives]:
    if raw is None:
        return None
    return VineyardRepresentatives(**raw)


def _counts(raw: dict[str, Any]) -> tuple[int, int]:
    return int(raw["transpositions"]), int(raw["switches"])


def _vineyard_of(raw: dict[str, Any], scale: str, coeff: int) -> Vineyard:
    t, s = _counts(raw)
    return Vineyard(
        dims=raw["dims"],
        offsets=raw["offsets"],
        times=raw["times"],
        births=raw["births"],
        deaths=raw["deaths"],
        birth_simplices=raw["birth_simplices"],
        death_simplices=raw["death_simplices"],
        transpositions=t,
        switches=s,
        scale=scale,  # type: ignore[arg-type]
        coeff=coeff,
        representatives=_reps_of(raw["representatives"]),
    )


_REPRESENTATIVES_DOC = """
    representatives
        A dict: ``times``, the times at which to extract representative
        cycles, each a finite number in ``[0, number of frames - 1]``, in
        the order returned; ``dims``, the homology dimensions (default every
        dimension present; ``[]`` returns none). One representative cycle
        per kept vine persisting at each requested time (``death > birth``
        at that time, or essential). Every transposition with crossing time
        ``<= t`` is applied before the snapshot at ``t`` is taken."""


def vineyard(
    complex: Any,
    frames: Sequence[Any],
    *,
    coeff: int = 2,
    min_persistence: float = 0,
    representatives: Optional[Mapping[str, Any]] = None,
) -> Vineyard:
    """The persistence vineyard of a filtered simplicial complex whose
    values change, by the transposition updates of [1].

    ``complex.filtrations`` are the values at time 0, and ``frames[m]`` (one
    value per simplex, in the complex's order) those at time ``m + 1``.
    Between two frames every value moves on a straight line, and the result
    follows every class of the persistence diagram through that homotopy
    over Z/``coeff``. The matrix decomposition behind ``persistence`` is
    computed once, at time 0, and repaired in time linear in the number of
    simplices each time two simplices adjacent in the filtration order
    exchange their places.

    The complex must be closed, and monotone at time 0 and at every frame;
    every value must be finite. Simplices of equal value keep their order,
    which at time 0 is the documented order of a ``Complex``: at a frame the
    vines' points with ``death > birth`` are the pairs of ``persistence`` of
    the complex with that frame's values. Memory bounds a vineyard before
    its size limits do: the decomposition keeps U and every column addition
    of the reduction at time 0, and transpositions fill it in further.

    Parameters
    ----------
    complex
        The complex at time 0, as ``persistence`` takes it.
    frames
        The values at times 1, 2, …: a sequence of arrays, one value per
        simplex each (a 2-D array is a sequence of its rows).
    coeff
        The prime ``p`` of the coefficient field Z/p, from 2 to 2^31 − 1.
    min_persistence
        Leave out the vines whose ``death - birth`` is at most
        ``min_persistence`` at every breakpoint; essential vines are always kept.
    {representatives}

    Returns
    -------
    Vineyard
        The vines by dimension, and within a dimension in the order of
        ``persistence(complex)`` at time 0.

    Raises
    ------
    ValueError
        A complex that is not closed or not monotone at some frame, a value
        that is not finite, a frame of the wrong length, or an option out of
        range; the message names the simplex or option.

    References
    ----------
    [1] Cohen-Steiner, Edelsbrunner and Morozov 2006:
        https://topolab.ai/tda/docs/references/#cohen-steiner-edelsbrunner-and-morozov-2006
    """
    c = complex_args(complex, "complex")
    p = check_coeff(coeff)
    mp = check_min_persistence(min_persistence)
    if isinstance(frames, (str, bytes, Mapping)) or not isinstance(frames, (Sequence, np.ndarray)):
        raise TypeError(f"frames must be a sequence of value arrays, got {kind(frames)}")
    n = c.filtrations.size
    count = len(frames) + 1
    rep = _rep_request(representatives, "vineyard", count - 1, 255)
    parts = [c.filtrations]
    for m in range(count - 1):
        frame = f64(frames[m], f"frames[{m}]")
        if frame.size != n:
            raise ValueError(f"frames[{m}] must have one value per simplex ({n}), got {frame.size}")
        parts.append(frame)
    every = np.ascontiguousarray(np.concatenate(parts))
    with engine("vineyard"):
        raw = _native.vineyard(c.vertices, c.offsets, every, count, mp, p, rep[1], rep[0], rep[3], rep[2])
    return _vineyard_of(raw, c.scale, p)


def _frame_list(v: object, name: str, plural: str, one: str) -> int:
    if isinstance(v, (str, bytes, Mapping)) or not isinstance(v, (Sequence, np.ndarray)):
        raise TypeError(f"{name} must be a sequence of {plural}, got {kind(v)}")
    if len(v) == 0:
        raise ValueError(f"{name} must hold at least one {one}, got none")
    return len(v)


def cubical_vineyard(
    images: Sequence[Any],
    *,
    coeff: int = 2,
    min_persistence: float = 0,
    representatives: Optional[Mapping[str, Any]] = None,
) -> CubicalVineyard:
    """The persistence vineyard of a sequence of images or volumes of one
    shape, following the classes of the sublevel-set diagram
    (T-construction, as ``cubical_persistence``) across frames over
    Z/``coeff``.

    Each image assigns values to the cells of one shared cubical complex:
    each top-dimensional cell takes its own value, each lower cell the
    minimum among the top cells containing it. Between consecutive images
    each cell's value moves linearly, and the vines follow that homotopy by
    the transposition updates of ``vineyard``. At image ``m`` the vine
    points with ``death > birth`` are the pairs of
    ``cubical_persistence(images[m], coeff=coeff)``. Cell values are
    interpolated rather than pixel values: a lower cell takes the linear
    interpolation of its two cell values, which can lie below the
    T-construction value of the interpolated image.

    Parameters
    ----------
    images
        The images, arrays of one shape with finite values (a 3-D array is a
        sequence of 2-D images).
    coeff
        The prime ``p`` of the coefficient field Z/p, from 2 to 2^31 − 1.
    min_persistence
        As ``vineyard``.
    {representatives}

    Returns
    -------
    CubicalVineyard
        Cells are bitmap positions, numbered as in ``CubicalComplex``.

    Raises
    ------
    ValueError
        No image, images of different shapes, a value that is not finite,
        or an option out of range.
    """
    p = check_coeff(coeff)
    mp = check_min_persistence(min_persistence)
    count = _frame_list(images, "images", "images (arrays of one shape)", "image")
    rep = _rep_request(representatives, "cubical_vineyard", count - 1, 255)
    first, shape = grid(images[0], "images[0]")
    parts = [first]
    for m in range(1, count):
        values, other = grid(images[m], f"images[{m}]")
        if other != shape:
            raise ValueError(
                f"images[{m}].shape must be the shape of images[0] ([{', '.join(map(str, shape))}]), got [{', '.join(map(str, other))}]"
            )
        parts.append(values)
    every = np.ascontiguousarray(np.concatenate(parts))
    with engine("cubical_vineyard"):
        raw = _native.cubical_vineyard(extents(shape), every, count, mp, p, rep[1], rep[0], rep[3], rep[2])
    t, s = _counts(raw)
    return CubicalVineyard(
        dims=raw["dims"],
        offsets=raw["offsets"],
        times=raw["times"],
        births=raw["births"],
        deaths=raw["deaths"],
        birth_cells=raw["birth_simplices"],
        death_cells=raw["death_simplices"],
        transpositions=t,
        switches=s,
        shape=shape,
        coeff=p,
        representatives=_reps_of(raw["representatives"]),
    )


def rips_vineyard(
    clouds: Sequence[Any],
    *,
    max_dim: int = 1,
    max_edge_length: float = math.inf,
    coeff: int = 2,
    min_persistence: float = 0,
    representatives: Optional[Mapping[str, Any]] = None,
) -> RipsVineyard:
    """The persistence vineyard of a moving point cloud, following the
    classes of the Vietoris–Rips diagram across frames over Z/``coeff``.

    ``clouds[m]`` holds the same points in the same order at time ``m``. One
    shared complex serves all clouds. Keep an edge if its minimum length over all frames is at most the limit. Different edges may qualify in different frames. Evaluate retained simplices at their full frame values.
    Use every simplex up to dimension
    ``max_dim + 1`` whose edges each have length at most
    ``max_edge_length`` in at least one cloud. Cloud ``m`` assigns each
    simplex the length of its longest edge there, as ``rips_complex`` does,
    and between consecutive clouds each simplex's value moves linearly; the
    vines follow that homotopy by the transposition updates of
    ``vineyard``. At cloud ``m`` the vine points with ``death > birth`` are
    the pairs of ``rips_persistence(clouds[m], max_dim=max_dim,
    coeff=coeff)``. With a finite ``max_edge_length`` every vine is exact
    while ``death`` is below ``max_edge_length``; a death at or above it
    says only that the class persists until at least ``max_edge_length``.

    Parameters
    ----------
    clouds
        The point clouds, each with the ``n`` points of ``d`` coordinates of
        ``clouds[0]``, finite (a 3-D array is a sequence of ``(n, d)``
        clouds).
    max_dim
        The highest homology dimension, an integer from 0 to 9.
    max_edge_length
        Keep only the simplices whose edges each have length at most this in
        at least one cloud, non-negative. Default ``inf``: every simplex up
        to dimension ``max_dim + 1``, so every vine is exact.
    coeff
        The prime ``p`` of the coefficient field Z/p, from 2 to 2^31 − 1.
    min_persistence
        As ``vineyard``.
    {representatives}

    Returns
    -------
    RipsVineyard
        The vines and the shared complex they index.

    Raises
    ------
    ValueError
        No cloud, clouds of different sizes, non-finite coordinates, two
        points whose squared distance overflows, or an option out of range.
    """
    md = int_(max_dim, "max_dim", 0, 9)
    cutoff = non_negative(max_edge_length, "max_edge_length")
    p = check_coeff(coeff)
    mp = check_min_persistence(min_persistence)
    count = _frame_list(clouds, "clouds", "point clouds", "point cloud")
    rep = _rep_request(representatives, "rips_vineyard", count - 1, md)
    first = check_points(clouds[0], "clouds[0]", squared_distances=True)
    parts = [first.coords]
    for m in range(1, count):
        c = check_points(clouds[m], f"clouds[{m}]", squared_distances=True)
        if c.d != first.d or c.n != first.n:
            raise ValueError(
                f"clouds[{m}] must have the {first.n} points of {first.d} coordinates of clouds[0], got {c.n} points of {c.d}"
            )
        parts.append(c.coords)
    every = np.ascontiguousarray(np.concatenate(parts))
    with engine("rips_vineyard"):
        raw = _native.rips_vineyard(every, first.d, count, cutoff, md, mp, p, rep[1], rep[0], rep[3], rep[2])
    v = _vineyard_of(raw, "edge_length", p)
    return RipsVineyard(
        dims=v.dims,
        offsets=v.offsets,
        times=v.times,
        births=v.births,
        deaths=v.deaths,
        birth_simplices=v.birth_simplices,
        death_simplices=v.death_simplices,
        transpositions=v.transpositions,
        switches=v.switches,
        scale="edge_length",
        coeff=p,
        representatives=v.representatives,
        complex=Complex(
            vertices=raw["vertices"], offsets=raw["complex_offsets"], filtrations=raw["filtrations"], scale="edge_length"
        ),
    )


for _f in (vineyard, cubical_vineyard, rips_vineyard):
    if _f.__doc__:
        _f.__doc__ = fill_doc(_f.__doc__, "representatives", _REPRESENTATIVES_DOC)
