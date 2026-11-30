"""``topolab_tda.experimental``: APIs that may change or go away in any
release.

``prepare_complex`` keeps a validated complex in native memory for
repeated persistence queries, and ``augmented_arrangement`` the augmented
arrangement of a two-parameter module for repeated barcodes along lines.
"""

from __future__ import annotations

from typing import Any, Union, overload

import numpy as np

from . import _native
from ._args import complex_args, diagram_of
from ._check import coeff as check_coeff, engine, min_persistence as check_min_persistence
from ._two_parameter import Lines, barcodes_of, lines_of, presentation_args
from ._types import Diagram, FiberedBarcode, Scale, SliceLine

__all__ = ["AugmentedArrangement", "PreparedComplex", "augmented_arrangement", "prepare_complex"]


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


class AugmentedArrangement:
    """The augmented arrangement of a presented module, built once by
    ``augmented_arrangement`` and held in native memory, answering
    ``fibered_barcode`` from the barcode template of each line's cell. Use it
    as a context manager, or call ``dispose`` when done; the arrangement is
    also freed when the object is collected."""

    __slots__ = ("_anchors", "_cells", "_native", "_templates")

    def __init__(self, native: Any, anchors: np.ndarray, cells: int, templates: int) -> None:
        self._native = native
        self._anchors = anchors
        self._cells = cells
        self._templates = templates

    @property
    def anchors(self) -> np.ndarray:
        """The anchors kept, an ``(k, 2)`` array of grades: the least upper
        bounds of two incomparable grades whose order along a line decides
        the barcode. Each is a segment of the arrangement in the space of
        lines."""
        return self._anchors

    @property
    def cells(self) -> int:
        """The number of cells (faces of the arrangement)."""
        return self._cells

    @property
    def templates(self) -> int:
        """The number of distinct barcode templates among the cells."""
        return self._templates

    @property
    def disposed(self) -> bool:
        """``True`` once ``dispose`` has released the native arrangement."""
        return bool(self._native.disposed)

    @overload
    def fibered_barcode(self, lines: Union[SliceLine, dict[str, Any]]) -> FiberedBarcode: ...
    @overload
    def fibered_barcode(self, lines: Union[list[Any], tuple[Any, ...]]) -> list[FiberedBarcode]: ...
    def fibered_barcode(self, lines: Lines) -> Union[FiberedBarcode, list[FiberedBarcode]]:
        """The barcode along a line, or along each line of a list or tuple:
        the same arrays as ``fibered_barcode(presentation, lines)``, read off
        the template of the line's cell. The lines are read as there. Every
        barcode is an independent copy.

        Raises
        ------
        RuntimeError
            The arrangement is disposed.
        TypeError, ValueError
            A line as ``fibered_barcode`` refuses it.
        """
        if self.disposed:
            raise RuntimeError("augmented arrangement has been disposed")
        many, flat, angles = lines_of(lines)
        with engine("augmented_arrangement"):
            pairs, offsets, built = self._native.barcodes(flat, angles)
        return barcodes_of(pairs, offsets, built, many)

    def dispose(self) -> None:
        """Release the native arrangement. Idempotent."""
        self._native.dispose()

    def __enter__(self) -> AugmentedArrangement:
        return self

    def __exit__(self, *exc: object) -> None:
        self.dispose()

    def __repr__(self) -> str:
        state = "disposed" if self.disposed else f"{self._cells} cells, {self._templates} templates"
        return f"<AugmentedArrangement {state}, {self._anchors.shape[0]} anchors>"


def augmented_arrangement(presentation: Any) -> AugmentedArrangement:
    """**Experimental.** The augmented arrangement of a presented module [1]:
    the lines of non-negative slope cut into cells, each with a barcode
    template, so that the barcode along any line costs locating its cell and
    one push per grade. Building it costs about one vineyard update per pair
    of cells and grades exchanged; the number of cells grows with the square
    of the number of anchors, so a large module is first coarsened
    (``coarsen_presentation``).

    The arrangement is a copy, held in native memory until ``dispose`` (or
    until the handle is collected); every barcode is an independent copy and
    stays valid after disposal.

    Parameters
    ----------
    presentation
        A ``Presentation``, or a mapping with its fields.

    Returns
    -------
    AugmentedArrangement

    Raises
    ------
    TypeError, ValueError
        A presentation as ``bigraded_betti`` refuses it; also a
        ``ValueError`` (``input too large:``) for an arrangement past the
        engine's limits (coarsen the presentation).

    References
    ----------
    [1] Lesnick and Wright 2015: https://topolab.ai/tda/docs/references/#lesnick-and-wright-2015
    """
    p = presentation_args(presentation, "presentation")
    with engine("augmented_arrangement"):
        native = _native.TwoParameterArrangement(*p)
        stats = native.stats()
        anchors = native.anchors()
    return AugmentedArrangement(native, anchors.reshape(-1, 2), int(stats[2]), int(stats[3]))
