"""``topolab_tda.ladder``: persistence modules over commutative ladders
CL(n), computed from data.

Input is a ladder filtration: one simplicial complex in which every simplex
carries the column (1..n) at which it enters the lower row and the column
at which it enters the upper row (0 = never). The complex at vertex
``(c, r)`` of CL(n) holds the simplices that entered row ``r`` at a column
``<= c``; the upper row must contain the lower one and faces must enter no
later than their cofaces. This is the general model of [1], (5.1).

Two computations, both over GF(p) and both by zigzag persistence of
subcomplexes (the representation itself is never formed):

- ``decompose_cl4``: for CL(n), n ≤ 4, the exact indecomposable
  decomposition; on CL(4) the multiplicity of each of the 76
  indecomposables (55 intervals, 21 non-intervals N1…N21), from the ranks
  of the 76 alternating zigzag courses of the CL(4) course list
  (``cl4_catalogue``) and the inverse of their 76 × 76 matrix ([1], §4.1);
  CL(1), CL(2) and CL(3) by extension by zero into CL(4), reported on
  CL(n).
- ``interval_approximation`` and ``connected_persistence_diagram``: for
  CL(n), the source-sink interval approximation δ ([1], Definition 3.25,
  Remark 3.26) and the connected persistence diagram ([1], Definitions 4.5
  and 4.7) as a ``topolab.cpd.v2`` record.

A bad argument is a ``TypeError`` (wrong type) or a ``ValueError`` (out of
range, or refused by the engine with a message starting ``invalid
input:``); any other failure inside the engine is a ``RuntimeError``.

References
----------
[1] Hiraoka, Nakashima, Obayashi and Xu 2023:
    https://topolab.ai/tda/docs/references/#hiraoka-nakashima-obayashi-and-xu-2023
"""

from __future__ import annotations

import math
import re
from collections.abc import Mapping, Sequence
from dataclasses import dataclass
from typing import Any, Optional

import numpy as np

from . import _native
from ._args import points as check_points
from ._check import coeff as check_coeff, int_, is_number, js_number, kind, snake
from ._types import PointCloud

__all__ = [
    "CL4Course",
    "CL4Decomposition",
    "CL4Indecomposable",
    "CLnIndecomposable",
    "FlatLadderFiltration",
    "IntervalApproximation",
    "LadderFiltration",
    "LadderInterval",
    "PointCloud",
    "Summand",
    "cl4_catalogue",
    "cln_catalogue",
    "connected_persistence_diagram",
    "course_rank",
    "decompose_cl4",
    "flatten_ladder_filtration",
    "interval_approximation",
    "interval_name",
    "rips_thinning_model",
    "version",
]

_frozen = dataclass(frozen=True, eq=False, kw_only=True)


def version() -> str:
    """The version of the package and of its compiled module."""
    return str(_native.version())


# ---------------------------------------------------------------------------
# Input
# ---------------------------------------------------------------------------


@_frozen
class LadderFiltration:
    """A ladder filtration on CL(n). The simplices are given either as
    vertex lists (``simplices``) or flat (``offsets`` of length count + 1
    starting at 0, and the concatenated ``vertices``), each simplex's
    vertices in any order (the engine sorts them). ``lower[i]`` /
    ``upper[i]`` is the column (1..n) at which simplex ``i`` enters the
    lower / upper row, 0 for never."""

    n: int
    lower: Any
    upper: Any
    simplices: Optional[Sequence[Sequence[int]]] = None
    offsets: Any = None
    vertices: Any = None


@_frozen
class FlatLadderFiltration:
    """A ladder filtration in the flat form the engine takes and returns."""

    n: int
    offsets: np.ndarray
    vertices: np.ndarray
    lower: np.ndarray
    upper: np.ndarray


def _field(f: Any, key: str) -> Any:
    if isinstance(f, Mapping):
        return f.get(key)
    return getattr(f, key, None)


def _entry(v: object, name: str) -> int:
    if not is_number(v):
        raise TypeError(f"{name} must be a number, got {kind(v)}")
    x = float(v)  # type: ignore[arg-type]
    if not (math.isfinite(x) and x == math.floor(x) and 0 <= x <= 0xFFFFFFFF):
        raise ValueError(f"{name} must be an integer from 0 to 4294967295, got {js_number(v)}")  # type: ignore[arg-type]
    return int(v)  # type: ignore[call-overload]


def _array_like(v: object, name: str, what: str) -> Any:
    if v is None or isinstance(v, (str, bytes)) or not hasattr(v, "__len__"):
        raise TypeError(f"{name} must be {what}, got {kind(v)}")
    return v


def _u32(name: str, values: Any) -> np.ndarray:
    if isinstance(values, np.ndarray) and values.dtype == np.uint32 and values.ndim == 1:
        return np.ascontiguousarray(values)
    _array_like(values, name, "an array of integers")
    return np.array([_entry(values[i], f"{name}[{i}]") for i in range(len(values))], dtype=np.uint32)


def flatten_ladder_filtration(f: Any) -> FlatLadderFiltration:
    """The flat form of a filtration (a ``LadderFiltration``, a
    ``FlatLadderFiltration`` or a mapping with the same keys).

    Raises
    ------
    TypeError
        A filtration without its simplices, or an entry that is not a
        number.
    ValueError
        An entry that is not an integer from 0 to 2^32 − 1, or ``n`` below
        1.
    """
    if f is None or isinstance(f, (str, bytes, int, float)):
        raise TypeError(f"filtration must be a ladder filtration, got {kind(f)}")
    n = int_(_field(f, "n"), "n", 1)
    simplices = _field(f, "simplices")
    if simplices is not None:
        s_all = _array_like(simplices, "simplices", "an array of vertex lists")
        offsets = np.zeros(len(s_all) + 1, dtype=np.uint32)
        for i in range(len(s_all)):
            s = _array_like(s_all[i], f"simplices[{i}]", "an array of vertex ids")
            offsets[i + 1] = offsets[i] + len(s)
        vertices = np.zeros(int(offsets[-1]), dtype=np.uint32)
        for i in range(len(s_all)):
            s = s_all[i]
            for j in range(len(s)):
                vertices[offsets[i] + j] = _entry(s[j], f"simplices[{i}][{j}]")
    elif _field(f, "offsets") is not None and _field(f, "vertices") is not None:
        offsets = _u32("offsets", _field(f, "offsets"))
        vertices = _u32("vertices", _field(f, "vertices"))
    else:
        raise TypeError("filtration must give its simplices as `simplices` or as `offsets` and `vertices`")
    return FlatLadderFiltration(
        n=n, offsets=offsets, vertices=vertices, lower=_u32("lower", _field(f, "lower")), upper=_u32("upper", _field(f, "upper"))
    )


def _ladder_options(dim: object, coeff: object) -> tuple[int, int]:
    return int_(dim, "dim", 0, 61), check_coeff(coeff)


class _Engine:
    """``with _engine():`` around a native call: the npm package's names in
    its messages in snake_case."""

    def __enter__(self) -> None:
        return None

    def __exit__(self, kind_: Any, error: BaseException | None, tb: Any) -> bool:
        if isinstance(error, (ValueError, RuntimeError)) and error.args and isinstance(error.args[0], str):
            error.args = (snake(error.args[0]), *error.args[1:])
        return False


_engine = _Engine


# ---------------------------------------------------------------------------
# Intervals of CL(n)
# ---------------------------------------------------------------------------


@_frozen
class LadderInterval:
    """An interval of CL(n), [1] (4.2): a run ``(birth, last)`` in the upper
    row, the lower row, or both with ``upper.birth <= lower.birth <=
    upper.last <= lower.last``. Ends are inclusive."""

    upper: Optional[tuple[int, int]]
    lower: Optional[tuple[int, int]]


def _span(v: object, name: str) -> Optional[tuple[int, int]]:
    if v is None:
        return None
    if isinstance(v, (str, bytes)) or not isinstance(v, (Sequence, np.ndarray)) or len(v) != 2:
        raise TypeError(f"{name} must be None or a (birth, last) pair, got {kind(v)}")
    b, d = int_(v[0], f"{name}[0]", 1, 0xFFFFFFFF), int_(v[1], f"{name}[1]", 1, 0xFFFFFFFF)
    if b > d:
        raise ValueError(f"{name} must have birth <= last, got [{b}, {d}]")
    return (b, d)


def _check_interval(iv: object, name: str) -> LadderInterval:
    if iv is None or not (isinstance(iv, (LadderInterval, Mapping))):
        raise TypeError(f"{name} must be a ladder interval with upper and lower, got {kind(iv)}")
    up = _span(_field(iv, "upper"), f"{name}.upper")
    low = _span(_field(iv, "lower"), f"{name}.lower")
    if up is None and low is None:
        raise ValueError(f"{name} must have an upper row, a lower row or both")
    if up and low and not (up[0] <= low[0] <= up[1] <= low[1]):
        raise ValueError(
            f"{name} = [{up[0]},{up[1]}]_2 ⊔ [{low[0]},{low[1]}]_1 is not an interval of CL(n): (4.2) needs upper birth <= lower birth <= upper last <= lower last"
        )
    return LadderInterval(upper=up, lower=low)


def interval_name(iv: Any) -> str:
    """``[b,d]_1``, ``[b,d]_2`` or ``[b2,d2]_2 ⊔ [b1,d1]_1``.

    Raises
    ------
    TypeError, ValueError
        A value that is not a ``LadderInterval``.
    """
    i = _check_interval(iv, "iv")
    parts = []
    if i.upper:
        parts.append(f"[{i.upper[0]},{i.upper[1]}]_2")
    if i.lower:
        parts.append(f"[{i.lower[0]},{i.lower[1]}]_1")
    return " ⊔ ".join(parts)


def _intervals_from(flat: np.ndarray) -> tuple[LadderInterval, ...]:
    out = []
    for b2, d2, b1, d1 in flat.reshape(-1, 4).tolist():
        out.append(LadderInterval(upper=None if b2 == 0 else (b2, d2), lower=None if b1 == 0 else (b1, d1)))
    return tuple(out)


# ---------------------------------------------------------------------------
# Interval approximation and the connected persistence diagram
# ---------------------------------------------------------------------------


@_frozen
class IntervalApproximation:
    """The source-sink interval approximation of the homology in degree
    ``dim`` (arrays in interval order): ``intervals`` (every interval of
    CL(n): ``[b,d]_1``, ``[b,d]_2``, then two-row, each lexicographic),
    ``compressed`` (the ξss-compressed multiplicity, [1] Definition 3.16),
    ``delta`` (δ, Definition 3.25; may be negative), ``delta_tilde`` (δ̃,
    Definition 4.5) and ``has_negative`` (by Proposition 6.2 the module then
    has a non-interval summand)."""

    n: int
    dim: int
    coeff: int
    intervals: tuple[LadderInterval, ...]
    compressed: np.ndarray
    delta: np.ndarray
    delta_tilde: np.ndarray
    has_negative: bool


def interval_approximation(f: Any, *, dim: int, coeff: int = 2) -> IntervalApproximation:
    """The source-sink interval approximation of the homology in degree
    ``dim`` of a ladder filtration, from ``n(n+1)/2`` zigzag persistence
    computations ([1], Definition 3.25).

    Parameters
    ----------
    f
        A ladder filtration.
    dim
        The homology dimension q, an integer from 0 to 61.
    coeff
        The prime p of the coefficient field GF(p), from 2 to 2^31 − 1.

    Returns
    -------
    IntervalApproximation

    Raises
    ------
    TypeError, ValueError
        A filtration or option the checks or the engine refuse.

    References
    ----------
    [1] Hiraoka, Nakashima, Obayashi and Xu 2023:
        https://topolab.ai/tda/docs/references/#hiraoka-nakashima-obayashi-and-xu-2023
    """
    flat = flatten_ladder_filtration(f)
    q, p = _ladder_options(dim, coeff)
    with _engine():
        intervals, compressed, delta, delta_tilde = _native.ladder_interval_approximation(
            flat.n, flat.offsets, flat.vertices, flat.lower, flat.upper, q, p
        )
    return IntervalApproximation(
        n=flat.n,
        dim=q,
        coeff=p,
        intervals=_intervals_from(intervals),
        compressed=compressed,
        delta=delta,
        delta_tilde=delta_tilde,
        has_negative=bool((delta < 0).any()),
    )


_CITATION = (
    'Hiraoka, Nakashima, Obayashi, Xu, "Refinement of Interval Approximations for Fully Commutative Quivers", arXiv:2310.03649: '
    "Definition 3.16 (ξ-compressed multiplicity), Example 3.14 and Remark 4.9 (source-sink assignment ξss), Definition 3.25 and "
    "Remark 3.26 (interval approximation by Möbius inversion), Definition 4.5 (δ̃), Definition 4.7 (connected persistence diagram), "
    "Proposition 4.6 (rows are the row diagrams), Proposition 6.2 (a negative multiplicity witnesses a non-interval summand), (4.2)."
)

_META_KEYS = ("title", "provenance", "rows", "generator", "synthetic")


def _text(v: object, name: str) -> str:
    if not isinstance(v, str):
        raise TypeError(f"{name} must be a str, got {kind(v)}")
    if v.strip() == "":
        raise ValueError(f"{name} must not be empty")
    return v


def _check_approximation(a: object) -> IntervalApproximation:
    if not isinstance(a, IntervalApproximation):
        raise TypeError(f"a must be an interval approximation, got {kind(a)}")
    n = int_(a.n, "a.n", 2)
    int_(a.dim, "a.dim", 0)
    int_(a.coeff, "a.coeff", 2)
    dt = np.asarray(a.delta_tilde)
    if dt.dtype != np.int32:
        raise TypeError(f"a.delta_tilde must be an int32 array, got {kind(a.delta_tilde)}")
    if dt.size != len(a.intervals):
        raise ValueError(f"a.delta_tilde must have one entry per interval ({len(a.intervals)}), got length {dt.size}")
    for i, iv in enumerate(a.intervals):
        c = _check_interval(iv, f"a.intervals[{i}]")
        if (c.upper and c.upper[1] > n) or (c.lower and c.lower[1] > n):
            raise ValueError(f"a.intervals[{i}] leaves CL({n})")
    return a


def connected_persistence_diagram(a: IntervalApproximation, *, meta: Mapping[str, Any]) -> dict[str, Any]:
    """The connected persistence diagram ([1], Definition 4.7) as a
    ``topolab.cpd.v2`` record: a dict with ``line_segments`` for the segments between rows, ready for
    ``json.dumps``.

    Points carry exclusive deaths: the interval ``[b, d]`` of a row is the
    point ``(b, d + 1)``, and a two-row interval ``[b2,d2]_2 ⊔ [b1,d1]_1`` is
    the line segment from ``(b2, d2 + 1)`` to ``(b1, d1 + 1)``. Zero
    multiplicities are omitted. Line segment multiplicities can be negative.

    Parameters
    ----------
    a
        What ``interval_approximation`` returns, on a ladder of length at
        least 2 (CL(1) has no diagram).
    meta
        What the record says about its data: ``title`` and ``provenance``
        (non-empty strings, required), ``rows`` (a mapping with keys ``'1'``
        and ``'2'``, each a non-empty string; a row left out keeps its
        default), ``generator`` (default: this function and the package
        version) and ``synthetic`` (``True`` when the multiplicities were
        invented rather than computed from data; default ``False``).

    Returns
    -------
    dict
        The ``topolab.cpd.v2`` record.

    Raises
    ------
    TypeError, ValueError
        An approximation or a meta field the checks refuse, an unknown meta
        key included.

    References
    ----------
    [1] Hiraoka, Nakashima, Obayashi and Xu 2023:
        https://topolab.ai/tda/docs/references/#hiraoka-nakashima-obayashi-and-xu-2023
    """
    _check_approximation(a)
    if not isinstance(meta, Mapping):
        raise TypeError(f"meta must be a mapping, got {kind(meta)}")
    for key in meta:
        if key not in _META_KEYS:
            raise TypeError(f'connected_persistence_diagram: unknown meta field "{key}"')
    title = _text(meta.get("title"), "meta.title")
    provenance = _text(meta.get("provenance"), "meta.provenance")
    generator = None if meta.get("generator") is None else _text(meta["generator"], "meta.generator")
    synthetic = meta.get("synthetic")
    if synthetic is not None and not isinstance(synthetic, bool):
        raise TypeError(f"meta.synthetic must be a bool, got {kind(synthetic)}")
    rows: dict[str, str] = {"1": "the lower row", "2": "the upper row"}
    if meta.get("rows") is not None:
        given = meta["rows"]
        if not isinstance(given, Mapping):
            raise TypeError(f"meta.rows must be a mapping with keys '1' and '2', got {kind(given)}")
        for k, v in given.items():
            if str(k) not in ("1", "2"):
                raise ValueError(f'meta.rows may only describe rows "1" and "2", got "{k}"')
            _text(v, f"meta.rows[{k}]")
        rows = {**rows, **{str(k): v for k, v in given.items()}}
    upper: list[dict[str, Any]] = []
    lower: list[dict[str, Any]] = []
    line_segments: list[dict[str, Any]] = []
    dt = np.asarray(a.delta_tilde).tolist()
    for iv, k in zip(a.intervals, dt):
        if k == 0:
            continue
        if iv.upper and iv.lower:
            line_segments.append(
                {
                    "id": "",
                    "upper": {"birth": iv.upper[0], "death": iv.upper[1] + 1},
                    "lower": {"birth": iv.lower[0], "death": iv.lower[1] + 1},
                    "multiplicity": k,
                    "note": "negative: by Proposition 6.2 the module has a summand that is not an interval" if k < 0 else None,
                }
            )
        else:
            row = iv.upper or iv.lower
            assert row is not None
            (upper if iv.upper else lower).append(
                {"id": "", "birth": row[0], "death": row[1] + 1, "multiplicity": k, "note": None}
            )

    def point(x: dict[str, Any]) -> tuple[int, int]:
        return (x["birth"], x["death"])

    upper.sort(key=point)
    lower.sort(key=point)
    line_segments.sort(key=lambda x: (point(x["upper"]), point(x["lower"])))

    def ids(items: list[dict[str, Any]], prefix: str) -> list[dict[str, Any]]:
        return [{**x, "id": f"{prefix}{k + 1}"} for k, x in enumerate(items)]

    n = a.n
    return {
        "schema": "topolab.cpd.v2",
        "title": title,
        "synthetic": bool(synthetic) if synthetic is not None else False,
        "provenance": provenance,
        "generator": generator if generator is not None else f"topolab_tda.ladder {version()} (connected_persistence_diagram)",
        "citation": _CITATION,
        "ladder": {
            "length": n,
            "orientation": f"equi-oriented CL({n}): arrows point right along each row and up from row 1 to row 2",
            "rows": rows,
        },
        "homologyDimension": a.dim,
        "essentialAssignment": "source-sink ξss (Example 3.14, Remark 4.9)",
        "death": {
            "convention": "exclusive",
            "note": f"A point (b, d) records the interval [b, d−1]: the class is present at every ladder index from b through d−1 and absent at d. Deaths therefore run to n+1 = {n + 1} for a class present at the last index.",
        },
        "lifetime": "death − birth, in ladder indices: the number of indices at which the class is present.",
        "multiplicity": f"Computed over GF({a.coeff}). A point's multiplicity is δ̃ of its one-row interval, which by Proposition 4.6 is the multiplicity in that row's persistence diagram; a line segment's is δ of its two-row interval and may be negative, which by Proposition 6.2 witnesses a summand that is not an interval.",
        "upper": ids(upper, "u"),
        "lower": ids(lower, "l"),
        "line_segments": ids(line_segments, "k"),
    }


# ---------------------------------------------------------------------------
# CL(n), n ≤ 4: the exact decomposition
# ---------------------------------------------------------------------------


@_frozen
class CL4Indecomposable:
    """One of the 76 indecomposables of CL(4): its ``name`` (``[b,d]_1``,
    ``[b,d]_2``, ``[b2,d2]_2 ⊔ [b1,d1]_1``, or ``N1`` … ``N21``, [1] Fig.
    15), its ``interval`` (``None`` for a non-interval) and its dimensions at
    the 8 vertices, index ``(row − 1)·4 + column − 1``."""

    name: str
    interval: Optional[LadderInterval]
    dimension_vector: tuple[int, ...]


@_frozen
class CL4Course:
    """One of the 76 alternating zigzag courses of the CL(4) course list:
    labels as ``(column, row)``, alternating forward/backward from the first
    arrow."""

    id: str
    remark: str
    labels: tuple[tuple[int, int], ...]


@_frozen
class CL4Catalogue:
    """The 76 indecomposables (decomposition order) and the 76 courses."""

    indecomposables: tuple[CL4Indecomposable, ...]
    courses: tuple[CL4Course, ...]


@_frozen
class CLnIndecomposable:
    """An indecomposable of CL(n), ``n <= 4``, through its extension by zero
    into CL(4): its ``name`` on CL(n) (``N[upper row/lower row]`` by its
    CL(n) dimension vector for a non-interval when n < 4), its
    ``interval`` in CL(n) coordinates, its ``dimension_vector`` on CL(n)
    (index ``(row − 1)·n + column − 1``), and ``cl4_index`` and ``cl4_name``
    of its extension by zero."""

    name: str
    interval: Optional[LadderInterval]
    dimension_vector: tuple[int, ...]
    cl4_index: int
    cl4_name: str


@_frozen
class Summand(CLnIndecomposable):
    """A summand of a decomposition: an indecomposable and its
    multiplicity."""

    multiplicity: int


_catalogue: Optional[CL4Catalogue] = None
_cln: dict[int, tuple[CLnIndecomposable, ...]] = {}

_SPAN = re.compile(r"\[(\d+),(\d+)\]_(\d)")


def _parse_interval_name(name: str) -> Optional[LadderInterval]:
    if name.startswith("N"):
        return None
    upper = lower = None
    for b, d, r in _SPAN.findall(name):
        if r == "2":
            upper = (int(b), int(d))
        else:
            lower = (int(b), int(d))
    return LadderInterval(upper=upper, lower=lower)


def cl4_catalogue() -> CL4Catalogue:
    """The 76 indecomposables of CL(4) (decomposition order) and the 76
    courses of the course list."""
    global _catalogue
    if _catalogue is None:
        names, dv, off, lab, course_ids, remarks = _native.ladder_cl4_catalogue()
        dvl = dv.tolist()
        indecomposables = tuple(
            CL4Indecomposable(name=nm, interval=_parse_interval_name(nm), dimension_vector=tuple(dvl[8 * k : 8 * k + 8]))
            for k, nm in enumerate(names.split("\n"))
        )
        o, lb = off.tolist(), lab.tolist()
        rem = remarks.split("\n")
        courses = tuple(
            CL4Course(
                id=cid,
                remark=rem[i],
                labels=tuple((lb[2 * k], lb[2 * k + 1]) for k in range(o[i], o[i + 1])),
            )
            for i, cid in enumerate(course_ids.split("\n"))
        )
        _catalogue = CL4Catalogue(indecomposables=indecomposables, courses=courses)
    return _catalogue


def cln_catalogue(n: int) -> tuple[CLnIndecomposable, ...]:
    """The indecomposables of CL(n), ``n <= 4``, in the order of their
    extensions by zero in ``cl4_catalogue``: 3, 11, 29 and 76 of them for n
    = 1…4.

    Raises
    ------
    ValueError
        ``n`` not an integer from 1 to 4.
    """
    nn = int_(n, "n", 1, 4)
    if nn not in _cln:
        cl4_names = [x.name for x in cl4_catalogue().indecomposables]
        with _engine():
            idx, names, dv = _native.ladder_cln_catalogue(nn)
        dvl, il = dv.tolist(), idx.tolist()
        _cln[nn] = tuple(
            CLnIndecomposable(
                name=nm,
                interval=_parse_interval_name(nm),
                dimension_vector=tuple(dvl[2 * nn * i : 2 * nn * (i + 1)]),
                cl4_index=il[i],
                cl4_name=cl4_names[il[i]],
            )
            for i, nm in enumerate(names.split("\n"))
        )
    return _cln[nn]


@_frozen
class CL4Decomposition:
    """The decomposition of the homology in degree ``dim`` of a ladder
    filtration on CL(n), ``n <= 4``: the 76 course ranks and the 76
    multiplicities on CL(4) (of the extension by zero when n < 4), and the
    summands with non-zero multiplicity placed on CL(n)."""

    n: int
    dim: int
    coeff: int
    course_ranks: np.ndarray
    multiplicities: np.ndarray
    summands: tuple[Summand, ...]
    is_interval_decomposable: bool


def decompose_cl4(f: Any, *, dim: int, coeff: int = 2) -> CL4Decomposition:
    """The exact indecomposable decomposition of the degree-``dim`` homology
    over GF(p) of a ladder filtration on CL(n), ``n <= 4`` ([1], §4.1).

    76 zigzag persistence computations (one per course), then ``d = A⁻¹ r``
    solved exactly. For ``n < 4`` the filtration is extended by zero into
    CL(4), every entry column shifted by ``4 - n``, and the summands are
    mapped back to CL(n) by dropping those columns; extension by zero is
    fully faithful, so it preserves indecomposability and multiplicities.
    The engine refuses rather than return a non-integral or negative
    multiplicity.

    Parameters
    ----------
    f
        A ladder filtration with ``n <= 4``.
    dim
        The homology dimension q, an integer from 0 to 61.
    coeff
        The prime p of the coefficient field GF(p), from 2 to 2^31 − 1.

    Returns
    -------
    CL4Decomposition

    Raises
    ------
    TypeError, ValueError
        A filtration or option the checks or the engine refuse, ``n > 4``
        included.
    RuntimeError
        An engine failure.

    References
    ----------
    [1] Hiraoka, Nakashima, Obayashi and Xu 2023:
        https://topolab.ai/tda/docs/references/#hiraoka-nakashima-obayashi-and-xu-2023
    """
    flat = flatten_ladder_filtration(f)
    if flat.n > 4:
        raise ValueError(f"n must be at most 4 (CL(1)…CL(3) embed in CL(4)), got {flat.n}")
    q, p = _ladder_options(dim, coeff)
    with _engine():
        ranks, multiplicities = _native.ladder_decompose_cl4(flat.n, flat.offsets, flat.vertices, flat.lower, flat.upper, q, p)
    m = multiplicities.tolist()
    summands = tuple(
        Summand(**{k: getattr(x, k) for k in ("name", "interval", "dimension_vector", "cl4_index", "cl4_name")}, multiplicity=m[x.cl4_index])
        for x in cln_catalogue(flat.n)
        if m[x.cl4_index] > 0
    )
    if sum(s.multiplicity for s in summands) != sum(m):
        raise RuntimeError("topolab_tda.ladder: a summand meets the padded columns (engine bug)")
    return CL4Decomposition(
        n=flat.n,
        dim=q,
        coeff=p,
        course_ranks=ranks,
        multiplicities=multiplicities,
        summands=summands,
        is_interval_decomposable=all(s.interval is not None for s in summands),
    )


def course_rank(f: Any, labels: Sequence[Sequence[int]], *, dim: int, coeff: int = 2) -> int:
    """The course function ([1], (4.1)) of the degree-``dim`` homology: the
    multiplicity of the longest interval in the tour along an alternating
    zigzag course, labels as ``(column, row)`` (``F(1) → F(2) ← F(3) →
    …``). One zigzag computation.

    Raises
    ------
    TypeError, ValueError
        A filtration, label or option the checks or the engine refuse.

    References
    ----------
    [1] Hiraoka, Nakashima, Obayashi and Xu 2023:
        https://topolab.ai/tda/docs/references/#hiraoka-nakashima-obayashi-and-xu-2023
    """
    flat = flatten_ladder_filtration(f)
    q, p = _ladder_options(dim, coeff)
    if isinstance(labels, (str, bytes)) or not isinstance(labels, (Sequence, np.ndarray)):
        raise TypeError(f"labels must be a sequence of (column, row) pairs, got {kind(labels)}")
    lab = np.zeros(2 * len(labels), dtype=np.uint32)
    for i in range(len(labels)):
        label = _array_like(labels[i], f"labels[{i}]", "a (column, row) pair")
        if len(label) != 2:
            raise ValueError(f"labels[{i}] must be a [column, row] pair, got length {len(label)}")
        for j in range(2):
            lab[2 * i + j] = _entry(label[j], f"labels[{i}][{j}]")
    with _engine():
        return int(_native.ladder_course_rank(flat.n, flat.offsets, flat.vertices, flat.lower, flat.upper, lab, q, p))


# ---------------------------------------------------------------------------
# A model: nested point clouds
# ---------------------------------------------------------------------------


def rips_thinning_model(points: Any, *, keep: Sequence[Any], edge_lengths: Sequence[float], max_simplex_dim: int = 2) -> FlatLadderFiltration:
    """The thinning model ([1], §5.2) with Vietoris–Rips complexes.

    The upper row is the Rips filtration of the cloud, the lower row the
    Rips filtration of the points kept, both at the given edge lengths. Rips
    of a subset is the full subcomplex of Rips of the whole cloud, so the
    rows nest.

    Parameters
    ----------
    points
        A point cloud.
    keep
        Whether each point survives the thinning (is in the lower row's
        cloud), one entry per point: ``True`` or ``1`` to keep it, ``False``
        or ``0``.
    edge_lengths
        The edge lengths ``ℓ_1 < … < ℓ_n``, finite, non-negative and
        strictly increasing: a simplex enters at the first ``ℓ_i`` at least
        its diameter.
    max_simplex_dim
        The largest simplex dimension built (degree q needs q + 1), an
        integer from 0 to 8.

    Returns
    -------
    FlatLadderFiltration

    Raises
    ------
    TypeError, ValueError
        Input the checks refuse.

    References
    ----------
    [1] Hiraoka, Nakashima, Obayashi and Xu 2023:
        https://topolab.ai/tda/docs/references/#hiraoka-nakashima-obayashi-and-xu-2023
    """
    c = check_points(points, "points", squared_distances=True)
    if keep is None or isinstance(keep, (str, bytes)) or not hasattr(keep, "__len__"):
        raise TypeError(f"keep must be an array of booleans, got {kind(keep)}")
    if len(keep) != c.n:
        raise ValueError(f"keep must have one entry per point ({c.n}), got length {len(keep)}")
    in_lower = np.zeros(c.n, dtype=np.uint8)
    for i in range(c.n):
        k = keep[i]
        if not (isinstance(k, (bool, np.bool_)) or (is_number(k) and k in (0, 1))):
            raise TypeError(f"keep[{i}] must be a bool (or 0 or 1), got {kind(k)}")
        in_lower[i] = 1 if k else 0
    if edge_lengths is None or isinstance(edge_lengths, (str, bytes)) or not hasattr(edge_lengths, "__len__"):
        raise TypeError(f"edge_lengths must be an array of numbers, got {kind(edge_lengths)}")
    lengths = np.zeros(len(edge_lengths), dtype=np.float64)
    for i in range(len(edge_lengths)):
        x = edge_lengths[i]
        if not is_number(x):
            raise TypeError(f"edge_lengths[{i}] must be a number, got {kind(x)}")
        lengths[i] = x
    if lengths.size == 0:
        raise ValueError("edge_lengths must hold at least one edge length")
    for i in range(lengths.size):
        if not np.isfinite(lengths[i]):
            raise ValueError(f"edge_lengths[{i}] must be finite, got {js_number(lengths[i])}")
        if not (lengths[i] >= 0):
            raise ValueError(f"edge_lengths[{i}] must be non-negative, got {js_number(lengths[i])}")
        if i > 0 and not (lengths[i] > lengths[i - 1]):
            raise ValueError(
                f"edge_lengths must be strictly increasing, but edge_lengths[{i}] = {js_number(lengths[i])} follows {js_number(lengths[i - 1])}"
            )
    md = 2 if max_simplex_dim is None else int_(max_simplex_dim, "max_simplex_dim", 0, 8)
    with _engine():
        n, offsets, vertices, lower, upper = _native.ladder_rips_thinning(c.coords, c.d, in_lower, lengths, md)
    return FlatLadderFiltration(n=int(n), offsets=offsets, vertices=vertices, lower=lower, upper=upper)

