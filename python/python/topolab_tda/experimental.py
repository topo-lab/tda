"""``topolab_tda.experimental``: APIs that may change or go away in any
release.

``prepare_complex`` keeps a validated complex in native memory for
repeated persistence queries.
"""

from __future__ import annotations

from typing import Any

from . import _native
from ._args import complex_args, diagram_of
from ._check import coeff as check_coeff, engine, min_persistence as check_min_persistence
from ._types import Diagram, Scale

__all__ = ["PreparedComplex", "prepare_complex"]


class PreparedComplex:
    """A complex validated, copied and prepared once by ``prepare_complex``
    (canonical simplex order and boundary indices held in native memory),
    answering ``persistence`` without repeating that work. Use it as a
    context manager, or call ``dispose`` when done; the snapshot is also
    freed when the object is collected."""

    __slots__ = ("_native", "_scale", "_size", "_top")

    def __init__(self, native: Any, size: int, scale: Scale, top: int) -> None:
        self._native = native
        self._size = size
        self._scale = scale
        self._top = top

    @property
    def size(self) -> int:
        """The number of simplices of the snapshot."""
        return self._size

    @property
    def scale(self) -> Scale:
        """The scale of the snapshot's values, copied from the input
        (``'value'`` when it had none)."""
        return self._scale

    @property
    def disposed(self) -> bool:
        """``True`` once ``dispose`` has released the native snapshot."""
        return bool(self._native.disposed)

    def persistence(self, *, coeff: int = 2, min_persistence: float = 0) -> Diagram:
        """The persistence diagram of the snapshot: the same arrays, in the
        same order, as ``persistence(complex, coeff=…, min_persistence=…)``
        of the complex as it was when it was prepared. Every call runs the
        reduction; no diagram is cached.

        Raises
        ------
        RuntimeError
            The handle is disposed.
        ValueError
            An option out of range.
        """
        if self.disposed:
            raise RuntimeError("prepared complex has been disposed")
        p = check_coeff(coeff)
        mp = check_min_persistence(min_persistence)
        with engine("prepare_complex"):
            flat = self._native.persistence(p)
            return diagram_of(flat, self._top, self._scale, p, mp)

    def dispose(self) -> None:
        """Release the native snapshot. Idempotent."""
        self._native.dispose()

    def __enter__(self) -> PreparedComplex:
        return self

    def __exit__(self, *exc: object) -> None:
        self.dispose()

    def __repr__(self) -> str:
        state = "disposed" if self.disposed else f"{self._size} simplices"
        return f"<PreparedComplex {state}, scale {self._scale!r}>"


def prepare_complex(complex: Any) -> PreparedComplex:
    """**Experimental.** Validate, copy and prepare ``complex`` once, for
    repeated persistence queries (other fields, other ``min_persistence``
    cutoffs).

    The checks are those of ``persistence``: a complex that ``persistence``
    refuses, ``prepare_complex`` refuses with the same error. The snapshot is
    a copy: changing the input arrays afterwards does not change it. Every
    diagram is an independent copy and stays valid after disposal.

    Parameters
    ----------
    complex
        The complex, as ``persistence`` takes it.

    Returns
    -------
    PreparedComplex

    Raises
    ------
    TypeError, ValueError
        As ``persistence``.
    """
    c = complex_args(complex, "complex")
    with engine("prepare_complex"):
        native = _native.PreparedComplex(c.vertices, c.offsets, c.filtrations)
    return PreparedComplex(native, int(c.filtrations.size), c.scale, c.top)  # type: ignore[arg-type]
