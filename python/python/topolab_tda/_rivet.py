"""RIVET input data files, the input format RIVET 1.1's documentation
specifies, read into data, and the presentation of the module a file
describes (internal module; the package root re-exports the API).

The Rust crate reads the files (``parse_rivet_input`` and
``rivet_presentation`` in ``rust/tda-core/src/two_parameter/rivet.rs``), for
this package and the npm package alike; these functions check their
arguments and shape the result. A ``#`` line is a comment, a blank line is
ignored, a ``--`` line is a flag (``--name value``, the value the rest of the
line, ``True`` when there is none; a repeated flag keeps its last line), and
numbers are separated by spaces or commas where the documentation allows
commas. "Whitespace" is JavaScript's (``\\s``), so that a file reads the same
in both packages. A file that does not follow the documentation is refused
with a ``TypeError`` (a value of the wrong kind) or a ``ValueError`` (a wrong
count, an index out of range, an unknown ``--datatype``), and every message
names the 1-based line the error is on.
"""

from __future__ import annotations

from typing import Any

import numpy as np

from . import _native
from ._check import engine, int_, kind
from ._two_parameter import presentation_of
from ._types import Bifiltration, DistanceMatrix, Firep, FirepMatrix, PointCloud, Presentation, RivetInput


def _utf8(text: object) -> bytes:
    """The text as the UTF-8 bytes the engine reads, as the npm package's
    ``TextEncoder`` writes a JavaScript string: a surrogate that is not half
    of a pair is U+FFFD."""
    if not isinstance(text, str):
        raise TypeError(f"text must be a str, got {kind(text)}")
    try:
        return text.encode("utf-8")
    except UnicodeEncodeError:
        return text.encode("utf-16-le", "surrogatepass").decode("utf-16-le", "replace").encode("utf-8")


def _grades(flat: np.ndarray) -> np.ndarray:
    return flat.reshape(-1, 2)


def _input_of(raw: dict[str, Any]) -> RivetInput:
    """The engine's result as a ``RivetInput``."""
    datatype = raw["datatype"]
    fields: dict[str, Any] = {
        "datatype": datatype,
        "flags": {name: True if value is None else value for name, value in raw["flags"]},
        "max_distance": float(raw["max_distance"]),
    }
    if datatype in ("points", "points_fn"):
        fields["points"] = PointCloud(coords=raw["coords"], d=int(raw["d"]))
    if datatype in ("metric", "metric_fn"):
        n = int(raw["n"])
        fields["distances"] = DistanceMatrix(distances=raw["distances"].reshape(n, n))
    if datatype in ("points_fn", "metric_fn"):
        fields["values"] = raw["values"]
    if datatype == "bifiltration":
        fields["bifiltration"] = Bifiltration(
            dims=raw["dims"],
            grades=_grades(raw["grades"]),
            offsets=raw["offsets"],
            facets=raw["facets"],
            grade_offsets=raw.get("grade_offsets"),
        )
    if datatype == "firep":
        fields["firep"] = Firep(
            high=FirepMatrix(grades=_grades(raw["high_grades"]), offsets=raw["high_offsets"], rows=raw["high_rows"]),
            low=FirepMatrix(grades=_grades(raw["low_grades"]), offsets=raw["low_offsets"], rows=raw["low_rows"]),
            low_rank=int(raw["low_rank"]),
        )
    return RivetInput(**fields)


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
    be listed as a simplex, on any line of the file (a file with no simplex
    is the empty bifiltration, as in RIVET); with ``--xreverse``
    (``--yreverse``) the x (y) coordinate of every grade is negated (a
    negated zero stays zero), so that the result is an increasing
    bifiltration. The grades of a firep are as the file gives them; a
    firep's reverse flags are kept in ``flags`` only. ``--maxdist`` must be
    a decimal number, ``--homology`` an integer from 0 to 254, ``--xbins``
    and ``--ybins`` non-negative integers.

    The Rust crate reads the file (``parse_rivet_input``), as for the npm
    package's ``parseRivetInput``: the rules and the messages are the same;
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
        name, ``--datatype`` without a value, ``--maxdist``, ``--homology``,
        ``--xbins`` or ``--ybins`` without a number).
    ValueError
        A wrong count, an index out of range, a number that is not finite,
        a repeated simplex, a missing facet, an unknown ``--datatype``, or a
        ``--homology``, ``--xbins`` or ``--ybins`` out of range. Every
        message names the 1-based line the error is on.
    """
    data = _utf8(text)
    with engine("parse_rivet_input"):
        raw = _native.rivet_input(data)
    return _input_of(raw)


def rivet_presentation(text: str, *, degree: int | None = None) -> Presentation:
    """The minimal presentation of the module the RIVET input file ``text``
    describes, over Z/2, in degree ``degree`` or the file's ``--homology``,
    built as RIVET 1.1 builds it (by the Rust crate's
    ``rivet_presentation``):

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
    - A bifiltration gives ``bifiltration_presentation`` (no simplices, the
      zero module), a FIRep ``firep_presentation``.

    Rips bifiltrations go up to ``--maxdist``. Without ``degree`` the degree
    is the file's ``--homology``, and 0 without it, as in RIVET, where the
    other presentation functions default to 1; ``degree`` overrides the
    file, as ``-H`` on RIVET's command line does.

    ``--xbins`` and ``--ybins`` coarsen the module as RIVET does: on an axis
    with ``b`` bins whose bifiltration has more than ``b`` distinct grades
    (every cell's), the grid is the ``b`` values ``lo + k (hi − lo) / b``,
    ``k = 1 … b``, from the least grade ``lo`` to the greatest ``hi`` of the
    bifiltration on that axis, and every grade is rounded up to it
    (``coarsen_presentation``'s rounding). An axis with 0 bins or at most
    ``b`` distinct grades is left as it is. The grades of a Rips
    bifiltration are the function values, or minus the degrees from the
    largest degree to 0, and 0 and the length of every edge up to
    ``--maxdist``; those of a bifiltration every grade of every cell, of a
    FIRep the grades of its generators. To read the file's data, use
    ``parse_rivet_input``.

    Parameters
    ----------
    text
        The text of a RIVET input file.
    degree
        The homology degree (RIVET's ``-H``), an integer from 0 to 254.
        Default: the file's ``--homology``, else 0, as in RIVET.

    Returns
    -------
    Presentation

    Raises
    ------
    TypeError
        ``text`` not a str, ``degree`` not an int, or as
        ``parse_rivet_input``.
    ValueError
        As ``parse_rivet_input`` and the builder the file selects;
        ``--function user`` on a file without function values, a
        ``--function`` of another form, ``--yreverse`` on a Rips
        bifiltration, a negative ``--maxdist`` on one, a negative distance,
        or a degree out of range.

    References
    ----------
    [1] Lesnick and Wright 2015: https://topolab.ai/tda/docs/references/#lesnick-and-wright-2015
    """
    data = _utf8(text)
    d = None if degree is None else int_(degree, "degree", 0, 254)
    with engine("rivet_presentation"):
        raw, used = _native.rivet_presentation(data, d)
    return presentation_of(raw, used)
