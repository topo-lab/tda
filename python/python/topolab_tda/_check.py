"""Argument checks shared by the API (internal).

The checks and messages of the npm package's ``src/check.ts``, with the
names in snake_case. A value of the wrong type is a ``TypeError``; a value
out of range is a ``ValueError`` (the npm package's ``RangeError``). Both
messages name the parameter as the caller wrote it (``max_edge_length``,
``points.d``). Numbers in messages are spelled as JavaScript spells them
(``Infinity``, ``NaN``, ``1e-7``), so that a message is the npm package's.
"""

from __future__ import annotations

import math
import numbers
import re
import textwrap
from collections.abc import Mapping
from typing import Any, NoReturn

import numpy as np

# ---------------------------------------------------------------------------
# Messages
# ---------------------------------------------------------------------------


def js_number(v: float) -> str:
    """``v`` as JavaScript's ``String(v)`` spells it.

    The shortest digits that round-trip (Python's ``repr``), laid out by
    ECMAScript's ``Number::toString``: ``Infinity``, ``NaN``, ``1e-7``,
    ``0.5``, ``1e+21``, ``-0`` as ``0``.
    """
    if isinstance(v, (bool, np.bool_)):
        return "true" if v else "false"
    if isinstance(v, numbers.Integral):
        return str(int(v))
    v = float(v)
    if math.isnan(v):
        return "NaN"
    if math.isinf(v):
        return "Infinity" if v > 0 else "-Infinity"
    if v == 0:
        return "0"
    # repr's digits, the shortest that round-trip: v = 0.digits × 10^n.
    r = repr(abs(v))
    m, _, e = r.partition("e")
    whole, _, frac = m.partition(".")
    digits = whole + frac
    n = len(whole) + (int(e) if e else 0)
    stripped = digits.lstrip("0")
    n -= len(digits) - len(stripped)
    digits = stripped.rstrip("0")
    k = len(digits)
    if k <= n <= 21:
        body = digits + "0" * (n - k)
    elif 0 < n <= 21:
        body = digits[:n] + "." + digits[n:]
    elif -6 < n <= 0:
        body = "0." + "0" * (-n) + digits
    else:
        e = n - 1
        sign = "-" if e < 0 else "+"
        body = (digits if k == 1 else digits[0] + "." + digits[1:]) + "e" + sign + str(abs(e))
    return "-" + body if v < 0 else body


def kind(v: object) -> str:
    """How a wrong value is described in a message."""
    if v is None:
        return "None"
    if isinstance(v, np.ndarray):
        return f"an array of dtype {v.dtype} and shape {v.shape}"
    if isinstance(v, (list, tuple)):
        return f"a {type(v).__name__}"
    if isinstance(v, (bool, np.bool_)):
        return f"bool {v}"
    if isinstance(v, numbers.Number):
        return f"number {v}"
    if isinstance(v, str):
        return f"str {v!r}"
    return f"an object of type {type(v).__name__}"


_CAMEL = re.compile(r"\b([a-z][a-z0-9]*)((?:[A-Z][a-z0-9]*)+)\b")


def snake(message: str) -> str:
    """The npm package's camelCase names in ``message`` in snake_case
    (``maxEdgeLength`` → ``max_edge_length``, ``orderKDelaunayMosaic`` →
    ``order_k_delaunay_mosaic``); other words are left alone."""

    def one(m: re.Match[str]) -> str:
        head, tail = m.group(1), m.group(2)
        parts = re.findall(r"[A-Z]+[0-9]*(?![a-z])|[A-Z][a-z0-9]*", tail)
        return "_".join([head, *(p.lower() for p in parts)])

    return _CAMEL.sub(one, message)


# An engine message's leading routine name (``cech_complex: ``), after an
# optional ``invalid input: `` or ``input too large: `` (load.ts's ROUTINE).
_ROUTINE = re.compile(r"^((?:invalid input|input too large): )?[a-z][a-z0-9]*(?:_[a-z0-9]+)+: ")


def renamed(error: BaseException, fn: str) -> BaseException:
    """An engine refusal as the npm package's ``call(fn, …)`` reports it: the
    routine the engine names replaced by the API function ``fn``, and the
    names in snake_case."""
    if not error.args or not isinstance(error.args[0], str):
        return error
    message = error.args[0]
    if not isinstance(error, MemoryError) and _ROUTINE.match(message):
        message = _ROUTINE.sub(lambda m: f"{m.group(1) or ''}{fn}: ", message, count=1)
    error.args = (snake(message), *error.args[1:])
    return error


class _Call:
    """``with engine(fn):`` around a native call: its refusals renamed for
    the API function ``fn`` (``renamed``)."""

    __slots__ = ("fn",)

    def __init__(self, fn: str) -> None:
        self.fn = fn

    def __enter__(self) -> None:
        return None

    def __exit__(self, kind_: Any, error: BaseException | None, tb: Any) -> bool:
        if error is not None and isinstance(error, (ValueError, RuntimeError, MemoryError)):
            renamed(error, self.fn)
        return False


def engine(fn: str) -> _Call:
    """A context for the native calls of the API function ``fn``."""
    return _Call(fn)


def fill_doc(doc: str, key: str, text: str) -> str:
    """``doc`` with its line ``{key}`` replaced by ``text`` (numpydoc entries,
    written indented by 4) at that line's indentation: 4 spaces up to
    Python 3.12, none from 3.13 on, which strips a docstring's common
    indentation when it compiles it."""
    block = textwrap.dedent(text.strip("\n"))
    return re.sub(rf"^([ \t]*)\{{{key}\}}$", lambda m: textwrap.indent(block, m.group(1)), doc, flags=re.M)


def range_error(message: str) -> NoReturn:
    raise ValueError(message)


# ---------------------------------------------------------------------------
# Scalars
# ---------------------------------------------------------------------------

U32_MAX = 0xFFFFFFFF
INT32_MIN = -2147483648
INT32_MAX = 2147483647
MAX_COEFF = 2147483647
SAFE = 2**53 - 1


def is_number(v: object) -> bool:
    """A real number that is not a bool (a JavaScript number)."""
    return isinstance(v, numbers.Real) and not isinstance(v, (bool, np.bool_))


def num(v: object, name: str) -> float:
    """A number (any value; ranges are checked where they are known)."""
    if not is_number(v):
        raise TypeError(f"{name} must be a number, got {kind(v)}")
    return v  # type: ignore[return-value]


def _is_safe_integer(v: Any) -> bool:
    if isinstance(v, numbers.Integral):
        return -SAFE <= int(v) <= SAFE
    f = float(v)
    return math.isfinite(f) and f == math.floor(f) and abs(f) <= SAFE


def u32(v: object, name: str, lo: int, hi: int = U32_MAX) -> int:
    """An integer control in ``[lo, hi]``."""
    num(v, name)
    if not _is_safe_integer(v) or v < lo or v > hi:  # type: ignore[operator]
        raise ValueError(f"{name} must be an integer from {lo} to {hi}, got {js_number(v)}")  # type: ignore[arg-type]
    return int(v)  # type: ignore[call-overload]


def int_(v: object, name: str, lo: int, hi: int = 0x7FFFFFFF) -> int:
    """An integer in ``[lo, hi]`` (a count or a dimension)."""
    return u32(v, name, lo, hi)


def int_option(v: object, name: str, fallback: int, lo: int, hi: int = 0x7FFFFFFF) -> int:
    return fallback if v is None else int_(v, name, lo, hi)


def bool_(v: object, name: str) -> bool:
    if not isinstance(v, (bool, np.bool_)):
        raise TypeError(f"{name} must be a bool, got {kind(v)}")
    return bool(v)


def bool_option(v: object, name: str, fallback: bool) -> bool:
    return fallback if v is None else bool_(v, name)


def one_of(v: object, name: str, allowed: tuple[str, ...]) -> str:
    if not isinstance(v, str):
        raise TypeError(f"{name} must be a str, got {kind(v)}")
    if v not in allowed:
        listed = " or ".join(f'"{a}"' for a in allowed)
        raise ValueError(f'{name} must be {listed}, got "{v}"')
    return v


def not_nan(v: object, name: str) -> float:
    num(v, name)
    if math.isnan(v):  # type: ignore[arg-type]
        raise ValueError(f"{name} must not be NaN")
    return float(v)  # type: ignore[arg-type]


def positive(v: object, name: str) -> float:
    """A positive number or ``inf`` (a cutoff)."""
    num(v, name)
    if not (v > 0):  # type: ignore[operator]
        raise ValueError(f"{name} must be positive, got {js_number(v)}")  # type: ignore[arg-type]
    return float(v)  # type: ignore[arg-type]


def non_negative(v: object, name: str) -> float:
    """A non-negative number or ``inf`` (a cutoff that may be 0)."""
    num(v, name)
    if not (v >= 0):  # type: ignore[operator]
        raise ValueError(f"{name} must be non-negative, got {js_number(v)}")  # type: ignore[arg-type]
    return float(v)  # type: ignore[arg-type]


def finite(v: object, name: str) -> float:
    num(v, name)
    if not math.isfinite(v):  # type: ignore[arg-type]
        raise ValueError(f"{name} must be finite, got {js_number(v)}")  # type: ignore[arg-type]
    return float(v)  # type: ignore[arg-type]


def _is_prime(n: int) -> bool:
    if n < 2:
        return False
    if n % 2 == 0:
        return n == 2
    d = 3
    while d * d <= n:
        if n % d == 0:
            return False
        d += 2
    return True


def coeff(v: object) -> int:
    """A prime coefficient field ``coeff`` in ``[2, 2^31 - 1]``, default 2."""
    if v is None:
        return 2
    num(v, "coeff")
    if not _is_safe_integer(v) or v < 2 or v > MAX_COEFF or not _is_prime(int(v)):  # type: ignore[operator, call-overload]
        raise ValueError(f"coeff must be a prime from 2 to {MAX_COEFF}, got {js_number(v)}")  # type: ignore[arg-type]
    return int(v)  # type: ignore[call-overload]


def min_persistence(v: object) -> float:
    """The ``min_persistence`` option: a finite non-negative number, default 0."""
    if v is None:
        return 0.0
    num(v, "min_persistence")
    if not math.isfinite(v) or not (v >= 0):  # type: ignore[arg-type, operator]
        raise ValueError(f"min_persistence must be a finite non-negative number, got {js_number(v)}")  # type: ignore[arg-type]
    return float(v)  # type: ignore[arg-type]


def relative_projection_tolerance(v: object) -> float:
    """The ``relative_projection_tolerance`` option: a finite non-negative number, or
    ``None`` (off, the engine's NaN)."""
    if v is None:
        return math.nan
    num(v, "relative_projection_tolerance")
    if not math.isfinite(v) or not (v >= 0):  # type: ignore[arg-type, operator]
        raise ValueError(f"relative_projection_tolerance must be a finite non-negative number, got {js_number(v)}")  # type: ignore[arg-type]
    return float(v)  # type: ignore[arg-type]


# ---------------------------------------------------------------------------
# Arrays
# ---------------------------------------------------------------------------


def f64(v: object, name: str) -> np.ndarray:
    """A one-dimensional float64 C-order array of ``v`` (anything
    ``numpy.asarray`` reads as numbers); a bool or non-numeric array is a
    ``TypeError``."""
    if isinstance(v, np.ndarray) and v.dtype == np.float64 and v.ndim == 1 and v.flags.c_contiguous:
        return v
    try:
        a = np.asarray(v)
    except (TypeError, ValueError) as e:
        raise TypeError(f"{name} must be an array of numbers, got {kind(v)}") from e
    if a.dtype == np.bool_ or a.dtype.kind not in "iuf" and a.size > 0:
        raise TypeError(f"{name} must be an array of numbers, got {kind(v)}")
    if a.ndim != 1:
        if a.ndim == 0:
            raise TypeError(f"{name} must be an array of numbers, got {kind(v)}")
        a = a.reshape(-1)
    return np.ascontiguousarray(a, dtype=np.float64)


def f64_flat(v: object, name: str) -> np.ndarray:
    """``f64`` of an array of any shape, read in C order."""
    try:
        a = np.asarray(v)
    except (TypeError, ValueError) as e:
        raise TypeError(f"{name} must be an array of numbers, got {kind(v)}") from e
    if a.ndim == 0 or (a.dtype == np.bool_) or (a.dtype.kind not in "iuf" and a.size > 0):
        raise TypeError(f"{name} must be an array of numbers, got {kind(v)}")
    return np.ascontiguousarray(a.reshape(-1), dtype=np.float64)


def all_finite(values: np.ndarray, name: str) -> None:
    """Every entry finite, naming the first that is not."""
    bad = ~np.isfinite(values)
    if bad.any():
        i = int(np.argmax(bad))
        raise ValueError(f"{name}[{i}] must be finite, got {js_number(values[i])}")


def no_nan(values: np.ndarray, name: str) -> None:
    bad = np.isnan(values)
    if bad.any():
        i = int(np.argmax(bad))
        raise ValueError(f"{name}[{i}] must not be NaN")


def sized(length: int, expected: int, name: str, what: str) -> None:
    if length != expected:
        raise ValueError(f"{name} must have {what} ({expected}), got length {length}")


def integers(v: object, name: str, lo: int, hi: int, dtype: Any) -> np.ndarray:
    """An array of integers in ``[lo, hi]`` as ``dtype``, C order; a
    non-integer or out-of-range entry is a ``ValueError`` naming it."""
    if isinstance(v, np.ndarray) and v.dtype == dtype and v.ndim == 1:
        return np.ascontiguousarray(v)
    try:
        a = np.asarray(v)
    except (TypeError, ValueError) as e:
        raise TypeError(f"{name} must be an array of integers, got {kind(v)}") from e
    if a.ndim != 1:
        a = a.reshape(-1)
    if a.size == 0:
        return np.zeros(0, dtype=dtype)
    if a.dtype == np.bool_ or a.dtype.kind not in "iuf":
        j = 0
        for j, x in enumerate(a.tolist()):
            if not is_number(x):
                break
        raise TypeError(f"{name}[{j}] must be a number, got {kind(a.tolist()[j])}")
    if a.dtype.kind == "f":
        ok = np.isfinite(a) & (np.floor(a) == a) & (a >= lo) & (a <= hi)
    else:
        ok = (a >= lo) & (a <= hi) if a.dtype.kind == "i" or lo >= 0 else a <= hi
    if not ok.all():
        j = int(np.argmin(ok))
        raise ValueError(f"{name}[{j}] must be an integer from {lo} to {hi}, got {js_number(a[j].item())}")
    return np.ascontiguousarray(a, dtype=dtype)


def field_of(v: object, key: str) -> Any:
    """``v.key`` or ``v[key]``: a result object's field, or a mapping's."""
    if isinstance(v, Mapping):
        return v.get(key)
    return getattr(v, key, None)
