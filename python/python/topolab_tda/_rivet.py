"""RIVET input data files, the input format RIVET 1.1's documentation
specifies, read into data, and the presentation of the module a file
describes (internal module; the package root re-exports the API).

The parser is the npm package's (``src/rivet_input.ts``), rule for rule and
message for message: a ``#`` line is a comment, a blank line is ignored, a
``--`` line is a flag (``--name value``, the value the rest of the line,
``True`` when there is none; a repeated flag keeps its last line), and
numbers are separated by spaces or commas where the documentation allows
commas. "Whitespace" is JavaScript's (``\\s``), so that a file reads the same
in both packages. A file that does not follow the documentation is refused
with a ``TypeError`` (a value of the wrong kind) or a ``ValueError`` (a wrong
count, an index out of range, an unknown ``--datatype``), and every message
names the 1-based line the error is on.
"""

from __future__ import annotations

import math
import re
from collections.abc import Mapping
from dataclasses import dataclass
from typing import Any, Optional, Union

import numpy as np

from . import _native
from ._args import distance_matrix
from ._args import points as check_points
from ._check import SAFE, engine, f64, field_of, int_, js_number, kind
from ._two_parameter import (
    bifiltration_presentation,
    degree_rips_presentation,
    firep_presentation,
    function_rips_presentation,
)
from ._types import Bifiltration, DistanceMatrix, Firep, FirepMatrix, PointCloud, Presentation, RivetInput

#: JavaScript's whitespace and line terminators (``\s``, ``String.prototype.trim``).
_WS = "\t\n\v\f\r   " + "".join(chr(c) for c in range(0x2000, 0x200B)) + "    　﻿"
_WS_CLASS = "".join(f"\\u{ord(c):04x}" for c in _WS)
_SPACES = re.compile(f"[{_WS_CLASS}]+")
_SPACES_COMMAS = re.compile(f"[{_WS_CLASS},]+")
#: A decimal number as the documentation writes them: digits, with optional
#: sign, point and exponent (ASCII digits only, as JavaScript's ``\d``).
_DECIMAL = re.compile(r"[+-]?(?:[0-9]+(?:\.[0-9]*)?|\.[0-9]+)(?:[eE][+-]?[0-9]+)?")
#: ``--name value``: JavaScript's ``.`` stops at a line terminator.
_FLAG = re.compile(f"([^{_WS_CLASS}]+)(?:[{_WS_CLASS}]+([^\\n\\r\\u2028\\u2029]*))?")
_FUNCTION = re.compile(f"([a-z]+)\\[[{_WS_CLASS}]*([^\\]]*?)[{_WS_CLASS}]*\\]")

DATATYPES = ("points", "points_fn", "metric", "metric_fn", "bifiltration", "firep")
_DATATYPE_LIST = '"points", "points_fn", "metric", "metric_fn", "bifiltration" or "firep"'


def _trim(s: str) -> str:
    return s.strip(_WS)


def _words(text: str) -> list[str]:
    """The whitespace-separated tokens of a line (the bifiltration and firep
    formats allow no commas)."""
    return [t for t in _SPACES.split(text) if t != ""]


@dataclass
class _Line:
    """One data line: its 1-based number in the file and its text."""

    n: int
    text: str


def _decimal(token: str, n: int, name: str) -> float:
    if not _DECIMAL.fullmatch(token):
        raise TypeError(f'line {n}: {name} must be a decimal number, got "{token}"')
    v = float(token)
    if not math.isfinite(v):
        raise ValueError(f'line {n}: {name} must be a finite decimal number, got "{token}"')
    return v


def _whole(token: str, n: int, name: str) -> int:
    """A non-negative integer token; another kind is a ``TypeError``, a
    negative, fractional or too large one a ``ValueError``."""
    if not _DECIMAL.fullmatch(token):
        raise TypeError(f'line {n}: {name} must be a non-negative integer, got "{token}"')
    v = float(token)
    if not (math.isfinite(v) and v == math.floor(v) and abs(v) <= SAFE) or v < 0:
        raise ValueError(f'line {n}: {name} must be a non-negative integer, got "{token}"')
    return int(v)


def _numbers(line: _Line, name: str) -> list[float]:
    """The numbers of a data line, separated by spaces or commas."""
    tokens = [t for t in _SPACES_COMMAS.split(line.text) if t != ""]
    if not tokens:
        raise ValueError(f"line {line.n}: a data line must hold at least one {name}, got none")
    return [_decimal(t, line.n, name) for t in tokens]


def _point_cloud(lines: list[_Line]) -> PointCloud:
    """The cloud of the point lines; every line must have as many
    coordinates as the first."""
    first = _numbers(lines[0], "coordinate")
    d = len(first)
    coords = np.zeros(len(lines) * d)
    coords[:d] = first
    for i in range(1, len(lines)):
        row = _numbers(lines[i], "coordinate")
        if len(row) != d:
            raise ValueError(f"line {lines[i].n}: point must have {d} coordinates, got {len(row)}")
        coords[i * d : (i + 1) * d] = row
    return PointCloud(coords=coords, d=d)


def _distance_matrix(lines: list[_Line], values_count: Optional[int]) -> tuple[np.ndarray, int]:
    """The ``(n, n)`` distance matrix of the lines, full or only the entries
    above the diagonal (line ``i`` the distances from point ``i`` to the
    points after it), and ``n``. Both forms' first line has one number per
    line of the file, so the second line's length tells them apart; one line
    alone is a full 1 × 1 matrix, unless ``values_count`` says the space has
    two points."""
    rows = [_numbers(line, "distance") for line in lines]
    count = len(rows)
    if len(rows[0]) != count:
        raise ValueError(f"line {lines[0].n}: matrix row must have {count} entries, got {len(rows[0])}")
    full = values_count != 2 if count == 1 else len(rows[1]) == count
    if full:
        for i in range(1, count):
            if len(rows[i]) != count:
                raise ValueError(f"line {lines[i].n}: matrix row must have {count} entries, got {len(rows[i])}")
        return np.array(rows, dtype=np.float64).reshape(count, count), count
    n = count + 1
    for i in range(1, count):
        expected = count - i
        if len(rows[i]) != expected:
            entries = "entry" if expected == 1 else "entries"
            raise ValueError(f"line {lines[i].n}: matrix row must have {expected} {entries}, got {len(rows[i])}")
    distances = np.zeros((n, n))
    for i in range(count):
        for j in range(count - i):
            distances[i, i + 1 + j] = rows[i][j]
            distances[i + 1 + j, i] = rows[i][j]
    return distances, n


def _bifiltration(data: list[_Line], eof: int, xreverse: bool, yreverse: bool) -> Bifiltration:
    """The bifiltration of the simplex lines, ``vertices ; bigrades``, in
    the file's order; every facet must itself be listed as a simplex."""
    if not data:
        raise ValueError(f"line {eof}: bifiltration must list at least one simplex, got none")
    simplices: list[tuple[int, list[int], list[float]]] = []
    index_of: dict[str, int] = {}
    for line in data:
        parts = line.text.split(";")
        if len(parts) != 2:
            raise TypeError(f'line {line.n}: a simplex line must be "vertices ; bigrades", got "{line.text}"')
        vertices = [_whole(t, line.n, "vertex") for t in _words(parts[0])]
        if not vertices:
            raise ValueError(f"line {line.n}: a simplex must have at least one vertex, got none")
        if len(vertices) > 256:
            raise ValueError(f"line {line.n}: a simplex must have at most 256 vertices, got {len(vertices)}")
        vertices.sort()
        for i in range(1, len(vertices)):
            if vertices[i] == vertices[i - 1]:
                raise ValueError(f"line {line.n}: a simplex's vertices must be distinct, got {vertices[i]} twice")
        tokens = _words(parts[1])
        if not tokens or len(tokens) % 2 != 0:
            numbers = "number" if len(tokens) == 1 else "numbers"
            raise ValueError(f'line {line.n}: bigrades must be pairs "x y", got {len(tokens)} {numbers}')
        grades = [_decimal(t, line.n, "bigrade") for t in tokens]
        key = " ".join(str(v) for v in vertices)
        if key in index_of:
            raise ValueError(f'line {line.n}: a simplex must be listed once, got a second line for "{key}"')
        index_of[key] = len(simplices)
        simplices.append((line.n, vertices, grades))
    count = len(simplices)
    dims = np.zeros(count, dtype=np.uint8)
    offsets = np.zeros(count + 1, dtype=np.uint32)
    facets: list[int] = []
    for k, (n, vertices, _) in enumerate(simplices):
        dims[k] = len(vertices) - 1
        if len(vertices) > 1:
            for i in range(len(vertices)):
                key = " ".join(str(v) for j, v in enumerate(vertices) if j != i)
                f = index_of.get(key)
                if f is None:
                    raise ValueError(
                        f'line {n}: the facet with vertices "{key}" must be listed as a simplex, got no such line'
                    )
                facets.append(f)
        offsets[k + 1] = len(facets)
    multicritical = any(len(g) > 2 for _, _, g in simplices)
    flat: list[float] = []
    grade_offsets = np.zeros(count + 1, dtype=np.uint32) if multicritical else None
    for k, (_, _, g) in enumerate(simplices):
        for i in range(0, len(g), 2):
            x, y = g[i], g[i + 1]
            # A negated zero stays zero (and -0 stays -0, as in the npm package).
            flat.append(-x if xreverse and x != 0 else x)
            flat.append(-y if yreverse and y != 0 else y)
        if grade_offsets is not None:
            grade_offsets[k + 1] = len(flat) // 2
    return Bifiltration(
        dims=dims,
        grades=np.array(flat, dtype=np.float64).reshape(-1, 2),
        offsets=offsets,
        facets=np.array(facets, dtype=np.uint32),
        grade_offsets=grade_offsets,
    )


def _firep(data: list[_Line], eof: int) -> Firep:
    """The chain complex ``C2 → C1 → C0``: the ranks ``t s r`` on the first
    line, then ``t`` generator lines for C2 and ``s`` for C1, each ``x y ;
    row indices``, the rows of a C2 column indexing C1 and those of a C1
    column indexing C0, from 0."""
    if not data:
        raise ValueError(f'line {eof}: firep must list the ranks "t s r", got none')
    first = data[0]
    ranks = _words(first.text)
    if len(ranks) != 3:
        raise ValueError(f'line {first.n}: the firep ranks must be 3 numbers "t s r", got {len(ranks)}')
    t = _whole(ranks[0], first.n, "rank")
    s = _whole(ranks[1], first.n, "rank")
    r = _whole(ranks[2], first.n, "rank")
    # A double, as the npm package adds the ranks.
    expected = float(1 + t) + float(s)
    if len(data) < expected:
        raise ValueError(
            f"line {first.n}: firep must have {js_number(expected)} data lines (the ranks, {t} of C2 and {s} of C1), "
            f"got {len(data)}"
        )
    end = int(expected)
    if len(data) > end:
        raise ValueError(
            f"line {data[end].n}: firep must have {end} data lines (the ranks, {t} of C2 and {s} of C1), "
            "got an extra line"
        )

    def matrix(lines: list[_Line], rank: int, what: str) -> FirepMatrix:
        grades = np.zeros((len(lines), 2))
        offsets = np.zeros(len(lines) + 1, dtype=np.uint32)
        rows: list[int] = []
        for j, line in enumerate(lines):
            parts = line.text.split(";")
            if len(parts) != 2:
                raise TypeError(f'line {line.n}: a generator line must be "x y ; row indices", got "{line.text}"')
            bigrade = _words(parts[0])
            if len(bigrade) != 2:
                raise ValueError(f'line {line.n}: a generator\'s bigrade must be 2 numbers "x y", got {len(bigrade)}')
            grades[j, 0] = _decimal(bigrade[0], line.n, "bigrade")
            grades[j, 1] = _decimal(bigrade[1], line.n, "bigrade")
            for token in _words(parts[1]):
                row = _whole(token, line.n, "row index")
                if row >= rank:
                    raise ValueError(f"line {line.n}: row index must be below {rank} (the rank of {what}), got {row}")
                rows.append(row)
            offsets[j + 1] = len(rows)
        return FirepMatrix(grades=grades, offsets=offsets, rows=np.array(rows, dtype=np.uint32))

    return Firep(high=matrix(data[1 : 1 + t], s, "C1"), low=matrix(data[1 + t : end], r, "C0"), low_rank=r)


def parse_rivet_input(text: str) -> RivetInput:
    """Read the text of a RIVET input data file into data, as ``RivetInput``.

    The six kinds of file of RIVET 1.1 are read: ``points``, ``points_fn``,
    ``metric``, ``metric_fn``, ``bifiltration`` (multicritical allowed) and
    ``firep``; ``--datatype`` selects the kind, ``points`` when the flag is
    absent. A line that starts with ``#`` is a comment and a blank line is
    ignored. A line that starts with ``--`` is a flag, ``--name value``, the
    value the rest of the line (``True`` when there is none); a repeated
    flag keeps its last line. Where the documentation allows commas, numbers
    are separated by spaces or commas; the bifiltration and firep formats
    separate them by spaces only.

    A distance matrix is read in either of the two forms the documentation
    gives (the full matrix, or the entries above the diagonal, line ``i``
    holding the distances from point ``i`` to the points after it), and the
    upper-triangular one is expanded to the full symmetric matrix. A
    bifiltration keeps the file's simplex order, and every facet must itself
    be listed as a simplex, on any line of the file; with ``--xreverse``
    (``--yreverse``) the x (y) coordinate of every grade is negated (a
    negated zero stays zero), so that the result is an increasing
    bifiltration. The grades of a firep are as the file gives them; a
    firep's reverse flags are kept in ``flags`` only.

    The rules and the messages are the npm package's ``parseRivetInput``;
    whitespace is JavaScript's.

    Parameters
    ----------
    text
        The text of the file.

    Returns
    -------
    RivetInput

    Raises
    ------
    TypeError
        ``text`` not a str, or a file with a value of the wrong kind (a token
        that is not a number, a line without its semicolon, a flag without a
        name, ``--datatype`` or ``--maxdist`` without a value).
    ValueError
        A wrong count, an index out of range, a number that is not finite,
        a repeated simplex, a missing facet or an unknown ``--datatype``.
        Every message names the 1-based line the error is on.
    """
    if not isinstance(text, str):
        raise TypeError(f"text must be a str, got {kind(text)}")
    lines = text.split("\n")
    eof = max(1, len(lines) - (1 if lines[-1] == "" else 0))
    flags: dict[str, Union[str, bool]] = {}
    flag_line: dict[str, int] = {}
    data: list[_Line] = []
    for i, raw in enumerate(lines):
        t = _trim(raw)
        if t == "" or t.startswith("#"):
            continue
        if t.startswith("--"):
            m = _FLAG.fullmatch(t[2:])
            if m is None:
                raise TypeError(f'line {i + 1}: a flag must have a name after "--", got "{t}"')
            value = _trim(m.group(2) or "")
            flags[m.group(1)] = True if value == "" else value
            flag_line[m.group(1)] = i + 1
            continue
        data.append(_Line(i + 1, t))
    given = flags.get("datatype")
    if given is None:
        datatype = "points"
    elif given is True:
        raise TypeError(f"line {flag_line['datatype']}: --datatype must be followed by one of {_DATATYPE_LIST}, got no value")
    elif given not in DATATYPES:
        raise ValueError(f'line {flag_line["datatype"]}: --datatype must be one of {_DATATYPE_LIST}, got "{given}"')
    else:
        datatype = str(given)
    maxdist = flags.get("maxdist")
    max_distance = math.inf
    if maxdist is not None:
        if maxdist is True or not _DECIMAL.fullmatch(str(maxdist)):
            got = "no value" if maxdist is True else f'"{maxdist}"'
            raise TypeError(f"line {flag_line['maxdist']}: --maxdist must be a decimal number, got {got}")
        max_distance = float(str(maxdist))
    common: dict[str, Any] = {"datatype": datatype, "flags": flags, "max_distance": max_distance}
    if datatype == "points":
        if not data:
            raise ValueError(f"line {eof}: points must list at least one point, got none")
        return RivetInput(**common, points=_point_cloud(data))
    if datatype == "points_fn":
        if not data:
            raise ValueError(f"line {eof}: points_fn must list the function values and the points, got none")
        values = _numbers(data[0], "function value")
        if len(values) != len(data) - 1:
            raise ValueError(
                f"line {data[0].n}: values must have one value per point ({len(data) - 1}), got length {len(values)}"
            )
        return RivetInput(**common, points=_point_cloud(data[1:]), values=np.array(values, dtype=np.float64))
    if datatype == "metric":
        if not data:
            raise ValueError(f"line {eof}: metric must list a distance matrix, got none")
        return RivetInput(**common, distances=DistanceMatrix(distances=_distance_matrix(data, None)[0]))
    if datatype == "metric_fn":
        if not data:
            raise ValueError(f"line {eof}: metric_fn must list the function values and the distance matrix, got none")
        values = _numbers(data[0], "function value")
        if len(data) == 1:
            raise ValueError(f"line {eof}: metric_fn must list a distance matrix after the function values, got none")
        distances, n = _distance_matrix(data[1:], len(values))
        if len(values) != n:
            raise ValueError(f"line {data[0].n}: values must have one value per point ({n}), got length {len(values)}")
        return RivetInput(**common, distances=DistanceMatrix(distances=distances), values=np.array(values, dtype=np.float64))
    if datatype == "bifiltration":
        b = _bifiltration(data, eof, "xreverse" in flags, "yreverse" in flags)
        return RivetInput(**common, bifiltration=b)
    return RivetInput(**common, firep=_firep(data, eof))


# ---------------------------------------------------------------------------
# The module of a file
# ---------------------------------------------------------------------------

#: RIVET's built-in functions, ``--function name[parameter]``, and their
#: codes in the engine.
_BUILT_IN = {"balldensity": 0, "gaussian": 1, "eccentricity": 2}
_FUNCTION_FORMS = '"user", "balldensity[r]", "gaussian[σ]" or "eccentricity[p]" (the brackets may be empty)'


def _function_flag(value: object) -> Union[None, str, tuple[int, float]]:
    """``--function``: ``None`` when absent, ``'user'``, or a built-in
    function's code and parameter (NaN: RIVET's default)."""
    if value is None:
        return None
    if value == "user":
        return "user"
    m = _FUNCTION.fullmatch(value) if isinstance(value, str) else None
    if m is None or m.group(1) not in _BUILT_IN or (m.group(2) != "" and not _DECIMAL.fullmatch(m.group(2))):
        got = "no value" if value is True else f'"{value}"'
        raise ValueError(f"rivet_presentation: --function must be {_FUNCTION_FORMS}, got {got}")
    return _BUILT_IN[m.group(1)], math.nan if m.group(2) == "" else float(m.group(2))


def _built_in_values(space: object, f: tuple[int, float]) -> np.ndarray:
    """The values of a built-in function on the points or the metric space."""
    if isinstance(space, DistanceMatrix):
        data, _ = distance_matrix(space, "points")
        dim = 0
    else:
        c = check_points(space, "points")
        data, dim = c.coords, c.d
    with engine("rivet_presentation"):
        return _native.point_function(data, dim, f[0], f[1])


def _negated(values: object) -> np.ndarray:
    """The values negated, so that the filtration is by decreasing value
    (no ``-0``)."""
    if values is None:
        raise TypeError("values must be an array of numbers, got None")
    v = f64(values, "values")
    return np.where(v == 0, 0.0, -v)


def rivet_presentation(input: Union[str, RivetInput, Mapping[str, Any]], *, degree: int = 0) -> Presentation:
    """The minimal presentation of the module a RIVET input file describes,
    in degree ``degree``, over Z/2, the file given as its text or as
    ``parse_rivet_input`` read it, built as RIVET 1.1 builds it:

    - A point cloud or a metric space with function values (``points_fn``,
      ``metric_fn``) gives the function-Rips bifiltration
      (``function_rips_presentation``); ``--xreverse`` filters by decreasing
      value (the values negated), and ``--bifil degree`` gives the
      degree-Rips bifiltration instead.
    - Without function values (``points``, ``metric``) it is the degree-Rips
      bifiltration (``degree_rips_presentation``, whose first coordinate is
      minus the degree); ``--bifil function`` gives the function-Rips
      bifiltration of ``balldensity[]``, by decreasing value.
    - ``--function balldensity[r]``, ``gaussian[σ]`` or ``eccentricity[p]``
      computes the function on the points or the metric space (values in the
      file are not used) and gives its function-Rips bifiltration, whatever
      ``--bifil`` says: the ball density ``C·#{y : d(x, y) <= r}``, the
      Gaussian density ``C·Σ_y exp(−d(x, y)²/(2σ²))`` (``C`` makes the values
      sum to 1) and the eccentricity ``(Σ_y d(x, y)^p / n)^(1/p)``. Empty
      brackets take RIVET's defaults: ``r`` and ``σ`` RIVET 1.1's 20th
      percentile of the distances (entry ``⌊M/5⌋ − 1`` of the distances of
      all ``M`` pairs in increasing order, coincident points' zeros counted;
      0 when ``M < 5``, and then a point's density counts the points that
      coincide with it), and ``p = 1``. ``p`` may be any real number at least
      1, as RIVET's documentation defines it (RIVET 1.1 truncates it to an
      integer). The filtration is by decreasing value, with or without
      ``--xreverse``, as RIVET's documentation sets it.
    - A bifiltration gives ``bifiltration_presentation``, a FIRep
      ``firep_presentation``.

    Rips bifiltrations go up to ``--maxdist``.

    Parameters
    ----------
    input
        The text of a RIVET input file, or a ``RivetInput`` (or a mapping
        with its fields).
    degree
        The homology degree (RIVET's ``--homology``), an integer from 0 to
        254. Default 0, as in RIVET.

    Returns
    -------
    Presentation

    Raises
    ------
    TypeError
        As ``parse_rivet_input``, or an input that is neither a str nor a
        ``RivetInput`` or a mapping.
    ValueError
        As ``parse_rivet_input`` and the function the file selects;
        ``--function user`` on a file without function values, an unknown
        ``--function``, and ``--yreverse`` on a Rips bifiltration.

    References
    ----------
    [1] Lesnick and Wright 2015: https://topolab.ai/tda/docs/references/#lesnick-and-wright-2015
    """
    r = parse_rivet_input(input) if isinstance(input, str) else input
    if not isinstance(r, (RivetInput, Mapping)):
        raise TypeError(f"input must be the text of a RIVET input file or parse_rivet_input's result, got {kind(r)}")
    d = int_(degree, "degree", 0, 254)
    flags = field_of(r, "flags")
    if flags is None:
        flags = {}
    if not isinstance(flags, Mapping):
        raise TypeError(f"input.flags must be a dict, got {kind(flags)}")
    datatype = field_of(r, "datatype")
    rips = datatype not in ("bifiltration", "firep")
    fn = _function_flag(flags.get("function")) if rips else None
    if flags.get("yreverse") is not None and rips:
        raise ValueError("rivet_presentation: --yreverse would reverse the distances of a Rips bifiltration")
    max_edge_length = field_of(r, "max_distance")
    if max_edge_length is None:
        max_edge_length = math.inf
    space = field_of(r, "points")
    if space is None:
        space = field_of(r, "distances")
    if datatype in ("points", "metric"):
        if fn == "user":
            raise ValueError(f"rivet_presentation: --function user needs function values in the file (--datatype {datatype}_fn)")
        f = fn if fn is not None else (_BUILT_IN["balldensity"], math.nan) if flags.get("bifil") == "function" else None
        if f is None:
            return degree_rips_presentation(space, degree=d, max_edge_length=max_edge_length)
        values = _negated(_built_in_values(space, f))  # type: ignore[arg-type]
        return function_rips_presentation(space, values, degree=d, max_edge_length=max_edge_length)
    if datatype in ("points_fn", "metric_fn"):
        if fn is not None and fn != "user":
            values = _negated(_built_in_values(space, fn))  # type: ignore[arg-type]
            return function_rips_presentation(space, values, degree=d, max_edge_length=max_edge_length)
        if flags.get("bifil") == "degree":
            return degree_rips_presentation(space, degree=d, max_edge_length=max_edge_length)
        given = field_of(r, "values")
        values = _negated(given) if flags.get("xreverse") is not None else given
        return function_rips_presentation(space, values, degree=d, max_edge_length=max_edge_length)
    if datatype == "bifiltration":
        return bifiltration_presentation(field_of(r, "bifiltration"), degree=d)
    if datatype == "firep":
        return firep_presentation(field_of(r, "firep"), degree=d)
    raise ValueError(f"rivet_presentation: unknown datatype {kind(datatype)}")
