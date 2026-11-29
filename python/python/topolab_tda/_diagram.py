"""What is read off a persistence diagram: Betti numbers and curves,
landscapes, images, and the distances between two diagrams (internal
module; the package root re-exports the API)."""

from __future__ import annotations

import math
from collections.abc import Mapping, Sequence
from typing import Any, Literal, Union

import numpy as np

from . import _native
from ._args import pairs_array
from ._check import engine, f64, field_of, finite, int_, js_number, kind, no_nan, num
from ._types import DiagramMatching, ImageBounds, PersistenceImage

#: The most values a landscape or an image returns: 2^27 doubles, 1 GiB.
MAX_VALUES = 2**27


def _per_dimension(diagram: Any, name: str) -> list[np.ndarray]:
    """The pairs of each dimension, flat, after their checks: an even length
    and ``birth <= death`` without NaN in each pair."""
    pairs = field_of(diagram, "pairs")
    if pairs is None or isinstance(pairs, (str, bytes)) or not isinstance(pairs, (Sequence, np.ndarray)):
        raise TypeError(f"{name} must be a diagram (an object with pairs, one array per dimension), got {kind(diagram)}")
    out = []
    for k, p in enumerate(pairs):
        a = pairs_array(p, f"{name}.pairs[{k}]")
        _even(a, f"{name}.pairs[{k}]")
        b, d = a[0::2], a[1::2]
        bad = ~(b <= d)
        if bad.any():
            j = int(np.argmax(bad))
            i = 2 * j
            raise ValueError(
                f"{name}.pairs[{k}][{i}], [{i + 1}] = ({js_number(a[i])}, {js_number(a[i + 1])}) is not a persistence pair (need birth <= death, no NaN)"
            )
        out.append(a)
    return out


def _even(a: np.ndarray, name: str) -> None:
    if a.size % 2 != 0:
        raise ValueError(f"{name} must hold [birth, death] pairs (an even length), got length {a.size}")


def _pair_check(a: np.ndarray, name: str) -> None:
    """The pairs a landscape or an image reads: every birth finite, every
    death at least the birth or ``inf``."""
    _even(a, name)
    b, d = a[0::2], a[1::2]
    bad = ~(np.isfinite(b) & (d >= b))
    if bad.any():
        i = 2 * int(np.argmax(bad))
        raise ValueError(
            f"{name}[{i}], {name}[{i + 1}] = ({js_number(a[i])}, {js_number(a[i + 1])}) is not a pair this function reads (need a finite birth and death >= birth or Infinity)"
        )


def _packed(pairs: list[np.ndarray]) -> np.ndarray:
    """``[m, n_0 … n_(m−1)]``, then the m dimensions' pairs back to back."""
    head = np.array([len(pairs), *(p.size for p in pairs)], dtype=np.float64)
    return np.ascontiguousarray(np.concatenate([head, *pairs]) if pairs else head)


def betti_numbers(diagram: Any, t: float) -> np.ndarray:
    """The Betti numbers at ``t``, read off the diagram.

    Entry ``k`` is the number of pairs of Hₖ with ``birth <= t < death``, an
    essential class (death ``inf``) counted at every ``t >= birth``, ``t =
    inf`` included: the rank of Hₖ of the complex of the simplices valued
    ``<= t``. One entry per dimension of the diagram. Computed by the Rust
    core, by binary search in each dimension's sorted births and finite
    deaths.

    Parameters
    ----------
    diagram
        A ``Diagram`` (or any object with ``pairs``, one ``(n, 2)`` or flat
        array per dimension).
    t
        The value, not NaN.

    Returns
    -------
    numpy.ndarray
        uint32, one entry per dimension.

    Raises
    ------
    ValueError
        A pair with ``birth > death`` or NaN, or ``t`` NaN.
    """
    pairs = _per_dimension(diagram, "diagram")
    num(t, "t")
    if math.isnan(t):
        raise ValueError("t must not be NaN")
    with engine("betti_numbers"):
        out = _native.betti_numbers(_packed(pairs), float(t))
    return out.astype(np.uint32)


def betti_curve(diagram: Any, grid: Any) -> np.ndarray:
    """The Betti curves on ``grid`` (any order, no NaN): ``curves[k, i]`` is
    ``betti_numbers(diagram, grid[i])[k]``, by the Rust core.

    Parameters
    ----------
    diagram
        As ``betti_numbers``.
    grid
        The points at which to evaluate, no NaN.

    Returns
    -------
    numpy.ndarray
        uint32 of shape ``(dimensions, len(grid))``.

    Raises
    ------
    ValueError
        As ``betti_numbers``, or a NaN in ``grid``.
    """
    pairs = _per_dimension(diagram, "diagram")
    g = f64(grid, "grid")
    no_nan(g, "grid")
    with engine("betti_curve"):
        out = _native.betti_curve(_packed(pairs), g)
    return out.astype(np.uint32).reshape(len(pairs), g.size)


def persistence_landscape(pairs: Any, *, grid: Any, layers: int = 1) -> np.ndarray:
    """The persistence landscape of one dimension's pairs.

    ``λ_k(t)`` is the k-th largest of ``max(0, min(t - birth, death - t))``
    over the finite pairs, counted with multiplicity (0 when fewer than k
    pairs hold ``t`` strictly inside). Essential pairs carry no tent. Each
    value is one tent evaluated as ``min(t - birth, death - t)`` by the Rust
    core, so the result does not depend on how the work is ordered.

    Parameters
    ----------
    pairs
        One dimension's pairs, an ``(n, 2)`` array (or flat): finite births,
        deaths at least the birth or ``inf``.
    grid
        The points at which to evaluate, finite, any order.
    layers
        How many landscape functions, a positive integer (``layers *
        len(grid)`` at most 2^27).

    Returns
    -------
    numpy.ndarray
        float64 of shape ``(layers, len(grid))``: ``landscape[k - 1, i] =
        λ_k(grid[i])``.

    Raises
    ------
    ValueError
        A pair this function does not read, a grid point that is not finite,
        or too many values.
    """
    a = pairs_array(pairs, "pairs")
    _pair_check(a, "pairs")
    g = f64(grid, "grid")
    bad = ~np.isfinite(g)
    if bad.any():
        i = int(np.argmax(bad))
        finite(float(g[i]), f"grid[{i}]")
    n = int_(layers, "layers", 1)
    if n * g.size > MAX_VALUES:
        raise ValueError(f"layers · grid.length must be at most {MAX_VALUES} values, got {n} · {g.size}")
    with engine("persistence_landscape"):
        out = _native.persistence_landscape(a, 1, n, g)
    return out.reshape(n, g.size)


_BOUND_KEYS = ("birth_min", "birth_max", "pers_min", "pers_max")


def persistence_image(
    pairs: Any,
    *,
    resolution: Union[int, tuple[int, int]],
    bounds: Union[Literal["auto"], ImageBounds, Mapping[str, float]] = "auto",
    sigma: float = 0.1,
    weight_power: float = 1,
) -> PersistenceImage:
    """The persistence image of one dimension's pairs [1].

    Each finite pair with ``death > birth`` adds ``persistence **
    weight_power`` times the Gaussian ``exp(-((x - birth)² + (y -
    persistence)²) / (2 sigma²))``, evaluated at the pixel centres by the
    Rust core (each pixel's terms added in the order of the pairs). The
    Gaussian is not normalised: [1] and GUDHI's ``PersistenceImage`` divide
    it by ``2π sigma²``, so their values are these times ``1 / (2π
    sigma²)``. The result's ``values`` can be fed to
    ``cubical_persistence``.

    Parameters
    ----------
    pairs
        One dimension's pairs, as ``persistence_landscape`` reads them.
    resolution
        Pixels: ``n`` for ``n × n``, or ``(rows, columns)`` (rows along
        persistence, columns along birth); at most 2^27 pixels.
    bounds
        The region covered, an ``ImageBounds`` (or a mapping with its
        fields), or ``'auto'``: the finite pairs' births and persistences
        padded by 10 %, persistence from 0.
    sigma
        The standard deviation of the Gaussian at each pair, positive and
        finite.
    weight_power
        A pair weighs ``persistence ** weight_power``, finite.

    Returns
    -------
    PersistenceImage
        ``values`` of shape ``(rows, columns)``, and the bounds used.

    Raises
    ------
    ValueError
        A pair this function does not read, ``'auto'`` bounds without a
        finite pair, bounds that are empty or not finite, or an option out
        of range.

    References
    ----------
    [1] Adams et al. 2017: https://topolab.ai/tda/docs/references/#adams-et-al-2017
    """
    a = pairs_array(pairs, "pairs")
    _pair_check(a, "pairs")
    if isinstance(resolution, (bool, np.bool_)):
        raise TypeError(f"resolution must be a positive integer or (rows, columns), got {kind(resolution)}")
    if isinstance(resolution, (int, np.integer, float)):
        rows = columns = int_(resolution, "resolution", 1)
    elif isinstance(resolution, (Sequence, np.ndarray)) and not isinstance(resolution, (str, bytes)) and len(resolution) == 2:
        rows = int_(resolution[0], "resolution[0]", 1)
        columns = int_(resolution[1], "resolution[1]", 1)
    else:
        raise TypeError(f"resolution must be a positive integer or (rows, columns), got {kind(resolution)}")
    if rows * columns > MAX_VALUES:
        raise ValueError(f"resolution must give at most {MAX_VALUES} pixels, got {rows} × {columns}")
    auto = isinstance(bounds, str) and bounds == "auto"
    given = (0.0, 0.0, 0.0, 0.0)
    if auto:
        if not np.any(a[1::2] != math.inf):
            raise ValueError("bounds 'auto' needs a finite pair; give the bounds for a diagram without one")
    elif isinstance(bounds, (ImageBounds, Mapping)):
        if isinstance(bounds, Mapping):
            for key in bounds:
                if key not in _BOUND_KEYS:
                    raise TypeError(f'persistence_image: unknown option "bounds.{key}"')
        given = tuple(finite(field_of(bounds, k), f"bounds.{k}") for k in _BOUND_KEYS)  # type: ignore[assignment]
        if not (given[1] > given[0]) or not (given[3] > given[2]):
            raise ValueError("bounds must have birth_max > birth_min and pers_max > pers_min")
    else:
        raise TypeError(f"bounds must be 'auto' or an ImageBounds, got {kind(bounds)}")
    s = finite(sigma, "sigma")
    if not (s > 0):
        raise ValueError(f"sigma must be positive, got {js_number(s)}")
    w = finite(weight_power, "weight_power")
    with engine("persistence_image"):
        out = _native.persistence_image(a, rows, columns, auto, *given, s, w)
    return PersistenceImage(
        values=out[4:].reshape(rows, columns),
        shape=(rows, columns),
        bounds=ImageBounds(birth_min=float(out[0]), birth_max=float(out[1]), pers_min=float(out[2]), pers_max=float(out[3])),
    )


# ---------------------------------------------------------------------------
# Distances: the same code and messages as topolab-ot's
# ---------------------------------------------------------------------------


def _matching(out: np.ndarray) -> DiagramMatching:
    return DiagramMatching(distance=float(out[0]), matching=out[1:].astype(np.int32).reshape(-1, 2))


def diagram_wasserstein(D: Any, E: Any, *, order: float, internal_p: float = math.inf) -> DiagramMatching:
    """The exact Wasserstein distance of order ``order`` between two
    persistence diagrams of one homology dimension, with an optimal
    matching.

    Essential points (``death = inf``, ``birth = -inf``, or both) are
    matched among their own kind by their finite coordinate; differing
    counts of a kind give ``inf`` (as GUDHI and Hera [1]). Distances between
    points and to the diagonal are computed without overflow or underflow
    wherever they are representable. The distance is returned only when the
    powers it is summed from are: a distance to the power ``order`` that
    overflows, or a sum of powers below 2⁻⁹⁴⁰ while the diagrams differ, is
    refused. As ``W_q(kD, kE) = k W_q(D, E)``, scaling the diagrams (down
    for an overflow, up for an underflow) or a lower ``order`` brings the
    powers into range. Dense finite-point costs are limited to 16,777,216
    entries (128 MiB, about 4,096 finite points per side); a larger request
    is refused before allocation (use fewer points, or
    ``diagram_bottleneck``, which builds no matrix).

    Parameters
    ----------
    D, E
        The diagrams, ``(n, 2)`` arrays of ``(birth, death)`` (or flat).
    order
        The Wasserstein order q, finite and ``>= 1``. Required: GUDHI
        defaults to 1, Dionysus and giotto-tda to 2.
    internal_p
        The ground metric ``L_p`` between points, ``>= 1`` or ``inf``
        (GUDHI's default).

    Returns
    -------
    DiagramMatching
        ``distance``, and ``matching`` as ``(m, 2)`` int32 rows ``(i, j)``,
        ``-1`` for the diagonal; empty when ``distance`` is ``inf``.

    Raises
    ------
    ValueError
        An odd length, a NaN, a point that is not a pair, ``order`` or
        ``internal_p`` out of range, a power out of range, or too many
        finite points (the message starts with ``input too large:``).

    References
    ----------
    [1] Kerber, Morozov and Nigmetov 2017:
        https://topolab.ai/tda/docs/references/#kerber-morozov-and-nigmetov-2017
    """
    q = num(order, "order")
    p = num(internal_p, "internal_p")
    d = pairs_array(D, "D")
    e = pairs_array(E, "E")
    with engine("diagram_wasserstein"):
        return _matching(_native.diagram_wasserstein(d, e, float(q), float(p)))


def diagram_bottleneck(D: Any, E: Any) -> DiagramMatching:
    """The exact bottleneck distance (L∞ ground metric) between two
    persistence diagrams of one homology dimension, with an optimal
    matching.

    Essential points are matched as by ``diagram_wasserstein``, and
    differing counts give ``inf``. Distances between finite points and to
    the diagonal never overflow; a finite distance that a double cannot hold
    (matched essential points about 1e308 apart) is refused, as by
    ``diagram_wasserstein``.

    Parameters
    ----------
    D, E
        The diagrams, ``(n, 2)`` arrays of ``(birth, death)`` (or flat).

    Returns
    -------
    DiagramMatching

    Raises
    ------
    ValueError
        An odd length, a NaN, a point that is not a pair, or a distance a
        double cannot hold.
    """
    d = pairs_array(D, "D")
    e = pairs_array(E, "E")
    with engine("diagram_bottleneck"):
        return _matching(_native.diagram_bottleneck(d, e))
