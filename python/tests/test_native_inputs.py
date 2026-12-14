"""Arguments passed directly to the NumPy extension bypass Python validation."""

import numpy as np
import pytest
from topolab_tda import _native as native


def u32(*values):
    return np.array(values, dtype=np.uint32)


def f64(*values):
    return np.array(values, dtype=np.float64)


def test_native_prepared_lifetime_including_failed_reduction():
    handle = native.PreparedComplex(np.array([0, 1, 0, 1], np.int32), u32(0, 1, 2, 4), f64(0, 0, 3))
    with pytest.raises(ValueError, match="prime"):
        handle.persistence(4)
    assert not handle.disposed
    assert sorted(handle.persistence(3).reshape(-1, 3).tolist()) == [[0, 0, 3], [0, 0, np.inf]]
    handle.dispose()
    handle.dispose()
    assert handle.disposed
    with pytest.raises(RuntimeError, match="disposed"):
        handle.persistence(2)


def test_native_arrangement_retains_its_state_after_refused_lines():
    p = native.function_rips_presentation(f64(0, 2), 1, f64(0, 1), 2, 0)
    handle = native.TwoParameterArrangement(*p)
    for lines, angles in [([0], [0]), ([0, 0, 1, 1], [])]:
        with pytest.raises(ValueError, match="four numbers per line"):
            handle.barcodes(f64(*lines), np.array(angles, np.uint8))
    for axis, x, y in [("xRange", [0], []), ("yRange", [], [1, 2, 3])]:
        with pytest.raises(ValueError, match=axis):
            native.presentation_coarsen(*p, 1, 1, f64(*x), f64(*y))
    args = (f64(0, 0, 1, 1), np.array([0], np.uint8))
    pairs, offsets, lines = handle.barcodes(*args)
    assert offsets.tolist() == [0, 2]
    assert pairs.tolist().count(np.inf) == 1
    np.testing.assert_array_equal(lines, native.presentation_slices(*p, *args)[2])
    handle.dispose()
    assert handle.disposed
    with pytest.raises(RuntimeError, match="disposed"):
        handle.stats()


@pytest.mark.parametrize("dimensions,values,reason", [
    ([], [0], "Dimensions vector"),
    ([1], [], "Filtration values"),
    ([0], [0], "positive"),
    ([3], [0], "expected 3"),
    ([1]*17, [0], "at most 16"),
])
def test_native_cubical_shapes(dimensions, values, reason):
    with pytest.raises(ValueError, match=reason):
        native.cubical_persistence(u32(*dimensions), f64(*values), 2)


def test_native_packed_arrays_are_checked_before_reduction():
    with pytest.raises(ValueError, match="empty complex"):
        native.persistence(np.array([], np.int32), u32(0), f64(), 2)
    with pytest.raises(ValueError, match="whole number"):
        native.betti_curve(f64(1, 1.5, 2), f64(1))
    with pytest.raises(ValueError, match="kind"):
        native.rips_representatives(f64(0, 1), 1, 1, 1, 2, 3, 1, 0)
    with pytest.raises(ValueError, match="non-negative"):
        native.weighted_alpha_complex(f64(0, 0, 0, -1), 1, np.nan)


@pytest.mark.parametrize("order,text", [
    (-np.inf, "-Infinity"), (0.125, "0.125"), (-1.25e-8, "-1.25e-8"),
    (-1e25, "-1e+25"), (-1.25, "-1.25"),
])
def test_invalid_wasserstein_order_preserves_the_number(order, text):
    with pytest.raises(ValueError) as error:
        native.diagram_wasserstein(f64(0, 2), f64(0, 1), order, np.inf)
    assert str(error.value).endswith("got " + text)


def test_native_ladder_degree_column_and_label_limits():
    arrays = (u32(0, 1), u32(0), u32(1), u32(1))
    with pytest.raises(ValueError, match="n = 5"):
        native.ladder_decompose_cl4(5, *arrays, 0, 2)
    with pytest.raises(ValueError, match="dimension 62"):
        native.ladder_interval_approximation(1, *arrays, 62, 2)
    for labels, reason in [([1], "column, row"), ([1, 3], "row 3")]:
        with pytest.raises(ValueError, match=reason):
            native.ladder_course_rank(1, *arrays, u32(*labels), 0, 2)


def test_pending_interrupt_precedes_handle_access():
    """A signal pending at dispatch must leave a live snapshot intact."""
    import ctypes
    import operator
    import signal
    from functools import partial

    interrupt = ctypes.pythonapi["PyErr_SetInterrupt"]
    interrupt.argtypes = []
    interrupt.restype = None
    snapshot = native.PreparedComplex(np.array([0], np.int32), u32(0, 1), f64(2))
    presentation = native.function_rips_presentation(f64(0, 2), 1, f64(0, 1), 2, 0)
    arrangement = native.TwoParameterArrangement(*presentation)
    stats = arrangement.stats().copy()
    lines = f64(0, 0, 1, 1)
    angles = np.array([0], np.uint8)
    previous = signal.signal(signal.SIGINT, signal.default_int_handler)
    try:
        for handle, actions in [
            (snapshot, [partial(snapshot.persistence, 2)]),
            (
                arrangement,
                [arrangement.anchors, arrangement.stats, partial(arrangement.barcodes, lines, angles)],
            ),
        ]:
            for action in [*actions, partial(getattr, handle, "disposed"), handle.dispose]:
                # Queue SIGINT in the interpreter only. C iteration calls
                # the handle without returning to Python bytecode in between.
                with pytest.raises(KeyboardInterrupt):
                    list(map(operator.methodcaller("__call__"), (interrupt, action)))
                assert not handle.disposed
        assert snapshot.persistence(2).tolist() == [0, 2, np.inf]
        np.testing.assert_array_equal(arrangement.stats(), stats)
    finally:
        signal.signal(signal.SIGINT, previous)
        snapshot.dispose()
        arrangement.dispose()
    assert snapshot.disposed and arrangement.disposed
