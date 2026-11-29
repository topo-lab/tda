"""Refusals and edge cases of the Python layer itself: the type checks, the
conversions of NumPy input, the MemoryError of the zigzag conversion
budget, and no Rust panic reaching Python. (The value refusals the npm
package makes are compared with its messages in test_oracle.py.)"""

from __future__ import annotations

import dataclasses
import math
import random

import numpy as np
import pytest

import topolab_tda as t
import topolab_tda.experimental as experimental
import topolab_tda.ladder as ladder
from topolab_tda import _native

SQUARE = np.array([[0.0, 0], [1, 0], [1, 1], [0, 1]])


def test_unknown_and_missing_options_are_type_errors() -> None:
    with pytest.raises(TypeError, match="max_edge_lenght"):
        t.rips_persistence(SQUARE, max_edge_lenght=1)  # type: ignore[call-arg]
    with pytest.raises(TypeError, match="max_edge_length"):
        t.rips_complex(SQUARE)  # type: ignore[call-arg]
    with pytest.raises(TypeError):
        t.rips_persistence(SQUARE, 1)  # type: ignore[misc]  # options are keyword-only


@pytest.mark.parametrize(
    "call",
    [
        lambda: t.rips_persistence(np.array([1.0, 2.0])),
        lambda: t.rips_persistence("points"),
        lambda: t.rips_persistence(np.array([["a", "b"]])),
        lambda: t.rips_persistence(np.array([[True, False]])),
        lambda: t.rips_persistence(SQUARE, max_dim=True),
        lambda: t.rips_persistence(SQUARE, max_dim="1"),
        lambda: t.rips_persistence(SQUARE, coeff=None or "3"),
        lambda: t.cech_persistence(SQUARE, max_radius=1, complex=1),
        lambda: t.persistence(None),
        lambda: t.persistence({"vertices": [0], "offsets": [0, 1]}),
        lambda: t.persistence({"vertices": ["a"], "offsets": [0, 1], "filtrations": [0]}),
        lambda: t.cubical_persistence(np.array([["x"]])),
        lambda: t.zigzag_persistence([("insert", 0)]),
        lambda: t.zigzag_persistence(t.PackedZigzag(records=np.zeros(5, np.float32))),
        lambda: t.persistence_image([[0, 1]], resolution="4"),
        lambda: t.persistence_image([[0, 1]], resolution=4, bounds=[0, 1, 0, 1]),
        lambda: t.betti_numbers(None, 0),
        lambda: t.ellipsoids(SQUARE, neighbors=2, axes="PCA" and None),
        lambda: t.wings(SQUARE, q=0.5, theta=1, normals=None),
        lambda: t.vineyard(t.rips_complex(SQUARE, max_edge_length=2), "frames"),
        lambda: t.flatten([object()]),
        lambda: t.materialize(3),
        lambda: ladder.flatten_ladder_filtration(3),
        lambda: ladder.interval_name((1, 2)),
        lambda: ladder.rips_thinning_ladder(SQUARE, keep=[1, 0, 2, 1], edge_lengths=[1]),
    ],
)
def test_wrong_types_are_type_errors(call) -> None:
    with pytest.raises(TypeError):
        call()


def test_point_clouds_in_every_form_give_one_diagram() -> None:
    expected = t.rips_persistence(SQUARE)
    forms = [
        SQUARE.tolist(),
        SQUARE.astype(np.float32),
        SQUARE.astype(np.int64),
        np.asfortranarray(SQUARE),
        np.repeat(SQUARE, 2, axis=0)[::2],
        t.point_cloud(SQUARE.tolist()),
        t.PointCloud(coords=SQUARE.reshape(-1).tolist(), d=2),
    ]
    for f in forms:
        got = t.rips_persistence(f)
        for a, b in zip(expected.pairs, got.pairs, strict=True):
            assert np.array_equal(a, b)


def test_results_are_frozen() -> None:
    d = t.rips_persistence(SQUARE)
    with pytest.raises(dataclasses.FrozenInstanceError):
        d.coeff = 3  # type: ignore[misc]
    assert d.pairs[0].dtype == np.float64 and d.pairs[0].shape == (4, 2)
    assert d.pairs[0][-1, 1] == math.inf


def test_nan_is_refused_where_npm_refuses_it() -> None:
    with pytest.raises(ValueError, match=r"points.coords\[3\] must be finite, got NaN"):
        t.rips_persistence([[0, 0], [1, math.nan]])
    with pytest.raises(ValueError, match=r"image.values\[1\] must be finite, got NaN"):
        t.cubical_persistence([[0, math.nan]])
    with pytest.raises(ValueError, match="t must not be NaN"):
        t.betti_numbers(t.rips_persistence(SQUARE), math.nan)


def test_zigzag_object_conversion_budget_is_a_memory_error() -> None:
    class Many:
        """A sequence too long to convert, whose items are never read."""

        def __len__(self) -> int:
            return 26_843_546

        def __getitem__(self, i: int):  # pragma: no cover - never read
            raise AssertionError("read")

    from collections.abc import Sequence

    Sequence.register(Many)
    with pytest.raises(MemoryError, match="1073741824 byte object-conversion budget"):
        t.zigzag_persistence(Many())  # type: ignore[arg-type]


def test_a_disposed_prepared_complex_refuses() -> None:
    with experimental.prepare_complex(t.rips_complex(SQUARE, max_edge_length=2)) as p:
        first = p.persistence()
        assert np.array_equal(first.pairs[1], t.persistence(t.rips_complex(SQUARE, max_edge_length=2)).pairs[1])
    assert p.disposed
    with pytest.raises(RuntimeError, match="prepared complex has been disposed"):
        p.persistence()
    p.dispose()  # idempotent
    assert first.pairs[0].shape == (4, 2)  # the diagram outlives the handle


def test_messages_use_snake_case_names() -> None:
    with pytest.raises(ValueError, match="max_edge_length must be positive, got -1"):
        t.rips_complex(SQUARE, max_edge_length=-1)
    with pytest.raises(ValueError, match="^max_simplex_dim must be an integer"):
        t.rips_complex(SQUARE, max_edge_length=1, max_simplex_dim=-1)
    with pytest.raises(ValueError, match="internal_p"):
        t.diagram_wasserstein([[0, 1]], [[0, 2]], order=1, internal_p=0.5)


def test_no_engine_panic_reaches_python() -> None:
    """Every native function on random malformed arguments: refusals only,
    never a PanicException or a caught panic."""
    rng = np.random.default_rng(0)
    random.seed(0)
    f64 = [np.zeros(0), np.array([math.nan]), np.array([1.0, 2, 3]), np.array([math.inf, -math.inf, 0, 1e308]), rng.random(12)]
    i32 = [np.zeros(0, np.int32), np.array([0, 1, 0, 1], np.int32), np.array([-5, 7, 2**31 - 1], np.int32)]
    u32 = [np.zeros(0, np.uint32), np.array([0], np.uint32), np.array([0, 1, 2, 4], np.uint32), np.array([2**32 - 1], np.uint32)]
    flags = {"with_reps", "filter_dims", "with_values", "single", "auto_bounds", "with_simplices", "include_box_extents"}
    floats = {
        "max_edge_length", "threshold", "min_persistence", "order", "internal_p", "birth", "death", "max_radius",
        "max_squared_radius", "flat_tolerance", "axes_ratio", "q", "theta", "max_eps", "step_size", "alpha",
        "max_filtration", "max_alpha_square", "t", "sigma", "weight_power", "birth_min", "birth_max", "pers_min", "pers_max",
    }
    arrays_f = {
        "points", "coords", "matrix", "values", "frames", "clouds", "pairs", "grid", "d", "e", "diagram", "flat",
        "records", "normals_or_k", "rep_times", "filtrations", "thresholds", "colors",
    }
    arrays_u = {"offsets", "dimensions", "rep_dims", "lower", "upper", "labels"}
    for name in dir(_native):
        f = getattr(_native, name)
        if name.startswith("_") or not callable(f) or name in ("version", "PreparedComplex"):
            continue
        params = [p.strip() for p in (f.__text_signature__ or "()").strip("()").split(",") if p.strip()]
        for _ in range(60):
            args = []
            for p in params:
                if p in arrays_f:
                    args.append(random.choice(f64))
                elif p == "vertices":
                    args.append(random.choice(u32 if name.startswith("ladder") else i32))
                elif p in arrays_u:
                    args.append(random.choice(u32))
                elif p == "in_lower":
                    args.append(np.array([1, 0, 1], np.uint8))
                elif p in flags:
                    args.append(random.random() < 0.5)
                elif p in floats:
                    args.append(random.choice([0.0, -1.0, 0.5, math.inf, math.nan]))
                else:
                    args.append(random.choice([0, 1, 2, 3, 9, 64]))
            try:
                f(*args)
            except (ValueError, RuntimeError, MemoryError, OverflowError, TypeError) as e:
                assert "a panic in the engine" not in str(e), (name, args, e)
            except BaseException as e:  # a PanicException derives from BaseException
                raise AssertionError((name, args, repr(e))) from None
