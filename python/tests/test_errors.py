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
#: The square and its centre, the centre at function value 1: one class in
#: degree 1, created at (0, 1) and destroyed at (1, 1) and (0, 2^(1/2)).
CENTRE = np.array([[0.0, 0], [1, 0], [1, 1], [0, 1], [0.5, 0.5]])
PRESENTATION = t.function_rips_presentation(CENTRE, [0, 0, 0, 0, 1])
LINE = {"point": (0, 0), "direction": (0, 1)}
FIREP = t.Firep(
    high=t.FirepMatrix(grades=np.array([[2.0, 2]]), offsets=np.array([0, 3], np.uint32), rows=np.array([0, 1, 2], np.uint32)),
    low=t.FirepMatrix(
        grades=np.array([[1.0, 0], [0, 1], [1, 1]]),
        offsets=np.array([0, 2, 4, 6], np.uint32),
        rows=np.array([0, 1, 1, 2, 0, 2], np.uint32),
    ),
    low_rank=3,
)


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
        lambda: t.function_rips_presentation(SQUARE, "values"),
        lambda: t.function_rips_presentation("points", [0, 0, 0, 0]),
        lambda: t.function_rips_presentation(SQUARE, [0, 0, 0, 0], degree=True),
        lambda: t.degree_rips_presentation({"coords": [0, 0], "d": 2}),
        lambda: t.degree_rips_presentation(SQUARE, max_edge_length="1"),
        lambda: t.bifiltration_presentation([0, 1]),
        lambda: t.bifiltration_presentation({"dims": None, "grades": [0, 0], "offsets": [0, 0], "facets": []}),
        lambda: t.bifiltration_presentation({"dims": [0], "grades": ["a", "b"], "offsets": [0, 0], "facets": []}),
        lambda: t.bifiltration_presentation({"dims": [True], "grades": [0, 0], "offsets": [0, 0], "facets": []}),
        lambda: t.bigraded_betti(None),
        lambda: t.bigraded_betti({**dataclasses.asdict(PRESENTATION), "xs": "0 1"}),
        lambda: t.bigraded_betti({**dataclasses.asdict(PRESENTATION), "rows": 3}),
        lambda: t.fibered_barcode(PRESENTATION, 3),
        lambda: t.fibered_barcode(PRESENTATION, [LINE, "line"]),
        lambda: t.fibered_barcode(PRESENTATION, {"point": (0,), "direction": (1, 1)}),
        lambda: t.fibered_barcode(PRESENTATION, {"point": "xy", "direction": (1, 1)}),
        lambda: t.fibered_barcode(PRESENTATION, {"point": (0, 0), "direction": "up"}),
        lambda: t.fibered_barcode(PRESENTATION, {"point": (0, 0)}),
        lambda: t.fibered_barcode(PRESENTATION, t.SliceLine(point=(0, 0), angle="45")),  # type: ignore[arg-type]
        lambda: t.coarsen_presentation(PRESENTATION, x_range=(0,)),
        lambda: t.coarsen_presentation(PRESENTATION, xbins="2"),
        lambda: t.firep_presentation(dataclasses.replace(FIREP, low=None)),
        lambda: t.firep_presentation(dataclasses.replace(FIREP, low_rank="3")),
        lambda: t.firep_presentation((FIREP.high, FIREP.low, 3)),
        lambda: t.parse_rivet_input(b"0 0"),
        lambda: t.parse_rivet_input("0 0\n0 x"),
        lambda: t.parse_rivet_input("--datatype bifiltration\n0 1 2\n"),
        lambda: t.rivet_presentation(3),
        lambda: t.rivet_presentation(["0 0"]),
        lambda: t.rivet_presentation(b"0 0\n"),
        lambda: t.rivet_presentation(t.parse_rivet_input("0 0\n")),
        lambda: t.rivet_presentation({"datatype": "points", "flags": {}, "points": {"coords": [0, 0], "d": 2}}),
        lambda: experimental.augmented_arrangement(None),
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


def test_a_disposed_augmented_arrangement_refuses() -> None:
    with experimental.augmented_arrangement(PRESENTATION) as a:
        first = a.fibered_barcode(LINE)
        assert np.array_equal(first.pairs, [[1.0, math.sqrt(2)]])
        assert a.anchors.shape == (1, 2) and a.cells >= 1 and a.templates >= 1
    assert a.disposed
    with pytest.raises(RuntimeError, match="augmented arrangement has been disposed"):
        a.fibered_barcode(LINE)
    a.dispose()  # idempotent
    assert first.pairs.shape == (1, 2)  # the barcode outlives the handle


def test_two_parameter_inputs_in_every_form_give_one_result() -> None:
    """A presentation as the dataclass, as a dict with flat or (n, 2) index
    arrays, or with lists; a line as a SliceLine or a dict, its point and
    direction as tuples, lists or arrays."""
    expected = t.fibered_barcode(PRESENTATION, LINE).pairs
    fields = dataclasses.asdict(PRESENTATION)
    forms = [
        PRESENTATION,
        fields,
        {**fields, "generators": PRESENTATION.generators.reshape(-1), "relations": PRESENTATION.relations.reshape(-1)},
        {k: v.tolist() if isinstance(v, np.ndarray) else v for k, v in fields.items()},
    ]
    lines = [LINE, t.SliceLine(point=(0, 0), direction=(0, 1)), {"point": [0, 0], "direction": np.array([0.0, 2.0])}, {"point": (0, 0), "angle": 90}]
    for p in forms:
        for line in lines:
            assert np.array_equal(t.fibered_barcode(p, line).pairs, expected)
    assert t.fibered_barcode(PRESENTATION, []) == []
    many = t.fibered_barcode(PRESENTATION, (LINE, LINE))
    assert isinstance(many, list) and len(many) == 2
    b = t.bigraded_betti(PRESENTATION)
    assert b.b0.tolist() == [[0.0, 1.0]] and b.b1.shape == (2, 2) and b.b2.tolist() == [[1.0, math.sqrt(2)]]
    assert b.hilbert.shape == (PRESENTATION.ys.size, PRESENTATION.xs.size) and b.hilbert.dtype == np.uint32
    bifiltration = {"dims": [0, 0, 1], "grades": [[0, 0], [0, 0], [1, 2]], "offsets": [0, 0, 0, 2], "facets": [0, 1]}
    zero = t.bifiltration_presentation(bifiltration, degree=0)
    assert zero.generators.tolist() == [[0, 0], [0, 0]] and zero.relations.shape == (1, 2)
    assert t.bifiltration_presentation(t.Bifiltration(**{k: np.asarray(v) for k, v in bifiltration.items()}), degree=0).rows.tolist() == zero.rows.tolist()
    assert t.firep_presentation(FIREP).generators.shape == (1, 2)
    assert t.firep_presentation(dataclasses.asdict(FIREP)).generators.shape == (1, 2)


def test_two_parameter_value_refusals_name_the_parameter() -> None:
    with pytest.raises(ValueError, match=r"^values must have one function value per point \(5\), got length 4$"):
        t.function_rips_presentation(CENTRE, [0, 0, 0, 0])
    with pytest.raises(ValueError, match=r"^max_edge_length must be non-negative, got -1$"):
        t.degree_rips_presentation(SQUARE, max_edge_length=-1)
    with pytest.raises(ValueError, match=r"^degree must be an integer from 0 to 254, got 255$"):
        t.bifiltration_presentation({"dims": [0], "grades": [0, 0], "offsets": [0, 0], "facets": []}, degree=255)
    with pytest.raises(ValueError, match=r"^bifiltration.dims\[0\] must be an integer from 0 to 255, got 256$"):
        t.bifiltration_presentation({"dims": [256], "grades": [0, 0], "offsets": [0, 0], "facets": []})
    with pytest.raises(ValueError, match=r"^presentation.generators\[1\] must be an integer from 0 to 4294967295, got -1$"):
        t.bigraded_betti({**dataclasses.asdict(PRESENTATION), "generators": [0, -1]})
    with pytest.raises(ValueError, match=r"^lines\[1\].direction must be finite and not zero, got \[0, 0\]$"):
        t.fibered_barcode(PRESENTATION, [LINE, {"point": (0, 0), "direction": (0, 0)}])
    with pytest.raises(ValueError, match=r"^line.angle must be between 0 and 90 degrees, got 90.5$"):
        t.fibered_barcode(PRESENTATION, t.SliceLine(point=(0, 0), angle=90.5))
    with pytest.raises(ValueError, match=r"^x_range must have lo <= hi, got \[1, 0\]$"):
        t.coarsen_presentation(PRESENTATION, x_range=(1, 0))
    with pytest.raises(ValueError, match=r"^firep.low_rank must be an integer from 0 to 2147483647, got -1$"):
        t.firep_presentation(dataclasses.replace(FIREP, low_rank=-1))
    with pytest.raises(ValueError, match="composition of the two maps is not zero"):
        t.firep_presentation(dataclasses.replace(FIREP, low_rank=4, low=dataclasses.replace(FIREP.low, rows=np.array([0, 1, 1, 2, 0, 3], np.uint32))))
    with pytest.raises(ValueError, match="presentation: the axes must be finite and strictly increasing"):
        experimental.augmented_arrangement({**dataclasses.asdict(PRESENTATION), "xs": [1.0, 0.0]})


def test_rivet_files_are_read_as_the_npm_package_reads_them() -> None:
    """The parser's rules where Python and JavaScript differ by default:
    JavaScript's whitespace (no-break spaces separate numbers, a
    file-separator character does not), ASCII digits only, ``$`` at the very
    end, the rest of a flag's line up to a line terminator."""
    r = t.parse_rivet_input("--datatype points\r\n# comment\n\n0\u00a00\n1,\u20030\n--maxdist  2.5 \n")
    assert r.datatype == "points" and r.points is not None and r.points.d == 2
    assert r.points.coords.tolist() == [0.0, 0.0, 1.0, 0.0] and r.max_distance == 2.5
    assert r.flags == {"datatype": "points", "maxdist": "2.5"}
    with pytest.raises(TypeError, match='^line 1: coordinate must be a decimal number, got "0\x1c0"$'):
        t.parse_rivet_input("0\x1c0\n")
    with pytest.raises(TypeError, match='^line 1: coordinate must be a decimal number, got "\u0661"$'):
        t.parse_rivet_input("\u0661 0\n")
    with pytest.raises(TypeError, match='a flag must have a name after "--"'):
        t.parse_rivet_input("--name ab\r c\n0 0\n")  # JavaScript's "." stops at the carriage return
    r = t.parse_rivet_input("--xreverse\n--note two words\n--note last\n--datatype bifiltration\n0 ; -0 0 1 2\n")
    assert r.flags == {"xreverse": True, "note": "last", "datatype": "bifiltration"}
    assert r.bifiltration is not None and r.bifiltration.grades.tolist() == [[0.0, 0.0], [-1.0, 2.0]]
    assert math.copysign(1, r.bifiltration.grades[0, 0]) == -1  # -0 stays -0
    assert r.bifiltration.grade_offsets is not None and r.bifiltration.grade_offsets.tolist() == [0, 2]
    r = t.parse_rivet_input("--datatype metric_fn\n1 2\n0.5\n")
    assert r.distances is not None and r.distances.distances.tolist() == [[0.0, 0.5], [0.5, 0.0]]
    with pytest.raises(ValueError, match=r"^line 3: firep must have 18014398509481984 data lines"):
        t.parse_rivet_input("--datatype firep\n\n9007199254740991 9007199254740991 0\n")


def test_rivet_presentation_refusals() -> None:
    text = "0 0\n1 0\n0 1\n"
    with pytest.raises(ValueError, match="^rivet_presentation: --function user needs function values in the file"):
        t.rivet_presentation("--function user\n" + text)
    # Only the three built-in names ("constructor" is not one).
    with pytest.raises(ValueError, match="^rivet_presentation: --function must be"):
        t.rivet_presentation("--function constructor[]\n" + text)
    with pytest.raises(ValueError, match="^rivet_presentation: --yreverse would reverse"):
        t.rivet_presentation("--yreverse\n" + text)
    with pytest.raises(ValueError, match="^line 1: --maxdist must be non-negative, got -1$"):
        t.rivet_presentation("--maxdist -1\n" + text)
    with pytest.raises(ValueError, match="^line 3: distance must be non-negative, got -2$"):
        t.rivet_presentation("--datatype metric\n1 2\n-2\n")
    with pytest.raises(TypeError, match='^line 2: coordinate must be a decimal number, got "x"$'):
        t.rivet_presentation("0 0\nx 1\n")
    with pytest.raises(TypeError, match="^text must be a str, got an object of type RivetInput$"):
        t.rivet_presentation(t.parse_rivet_input(text))  # type: ignore[arg-type]
    p = t.rivet_presentation("--datatype points_fn\n--function balldensity[]\n1 2 3\n" + text)
    assert p.degree == 0 and p.generators.shape == (3, 2)
    assert t.rivet_presentation(text, degree=1).degree == 1


def test_rivet_file_flags() -> None:
    """``--homology`` is the degree without ``degree``, which overrides it;
    ``--xbins`` and ``--ybins`` coarsen as RIVET does (Betti numbers RIVET
    1.1.0 printed for these files); an empty bifiltration is the zero
    module; malformed flags are refused with their line."""
    square = "--datatype points_fn\n--homology 1\n0 0 0 0 3 5\n0 0\n1 0\n1 1\n0 1\n5 5\n9 9\n"
    p = t.rivet_presentation(square)
    assert p.degree == 1
    b = t.bigraded_betti(p)
    assert b.b0.tolist() == [[0.0, 1.0]] and b.b1.tolist() == [[0.0, math.sqrt(2)]] and b.b2.shape == (0, 2)
    q = t.rivet_presentation(square, degree=0)
    assert q.degree == 0 and t.bigraded_betti(q).b0.shape == (6, 2)
    assert t.rivet_presentation(square.replace("--homology 1\n", "")).degree == 0
    # Two bins over the bifiltration's x grades [0, 5], though the module's are all 0.
    b = t.bigraded_betti(t.rivet_presentation(square.replace("--homology 1\n", "--homology 1\n--xbins 2\n")))
    assert b.b0.tolist() == [[2.5, 1.0]] and b.b1.tolist() == [[2.5, math.sqrt(2)]]
    # 0.1, 0.2, 0.3 over [0, 0.3]: 0.1 stays on the first value.
    b = t.bigraded_betti(t.rivet_presentation("--datatype points_fn\n--xbins 3\n0 0.1 0.2 0.3\n0 0\n1 0\n3 0\n6 0\n"))
    assert np.allclose(b.b0, [[0.1, 0.0], [0.1, 0.0], [0.2, 0.0], [0.3, 0.0]], rtol=1e-12, atol=0)
    for text in ("--datatype bifiltration\n", "--datatype bifiltration\n--xbins 2\n", "--datatype firep\n0 0 0\n"):
        z = t.rivet_presentation(text, degree=1)
        assert z.generators.shape == (0, 2) and z.relations.shape == (0, 2) and z.offsets.tolist() == [0]
    r = t.parse_rivet_input("--datatype bifiltration\n")
    assert r.bifiltration is not None and r.bifiltration.dims.shape == (0,) and r.bifiltration.offsets.tolist() == [0]
    with pytest.raises(TypeError, match='^line 2: --homology must be an integer from 0 to 254, got "x"$'):
        t.rivet_presentation(square.replace("--homology 1", "--homology x"), degree=0)
    with pytest.raises(ValueError, match='^line 2: --homology must be an integer from 0 to 254, got "255"$'):
        t.parse_rivet_input(square.replace("--homology 1", "--homology 255"))
    with pytest.raises(TypeError, match="^line 2: --xbins must be a non-negative integer, got no value$"):
        t.rivet_presentation(square.replace("--homology 1", "--xbins"))
    with pytest.raises(ValueError, match='^line 2: --ybins must be a non-negative integer, got "-1"$'):
        t.rivet_presentation(square.replace("--homology 1", "--ybins -1"))
    with pytest.raises(TypeError, match="^degree must be"):
        t.rivet_presentation(square, degree="1")  # type: ignore[arg-type]


def test_rivet_text_is_read_as_javascript_encodes_it() -> None:
    """A lone surrogate is U+FFFD, as the npm package's TextEncoder writes
    it; two halves of a pair are the character they make."""
    with pytest.raises(TypeError, match='^line 1: coordinate must be a decimal number, got "1\ufffd"$'):
        t.parse_rivet_input("1\ud800 0\n")
    with pytest.raises(TypeError, match='^line 1: coordinate must be a decimal number, got "1\U0001f600"$'):
        t.parse_rivet_input("1\ud83d\ude00 0\n")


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
        "parameter",
    }
    arrays_f = {
        "points", "coords", "matrix", "values", "frames", "clouds", "pairs", "grid", "d", "e", "diagram", "flat",
        "records", "normals_or_k", "rep_times", "filtrations", "thresholds", "colors", "xs", "ys", "grades", "lines",
        "x_range", "y_range", "high_grades", "low_grades", "data",
    }
    arrays_u = {
        "offsets", "dimensions", "rep_dims", "lower", "upper", "labels", "generators", "relations", "facets",
        "grade_offsets", "high_offsets", "high_rows", "low_offsets", "low_rows",
    }
    u8 = [np.zeros(0, np.uint8), np.array([0], np.uint8), np.array([0, 0, 1], np.uint8), np.array([0, 0, 0, 1, 1, 1, 2], np.uint8), np.array([255], np.uint8)]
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
                elif p in arrays_u or (p == "rows" and "offsets" in params):  # CSR rows; persistence_image's are a count
                    args.append(random.choice(u32))
                elif p == "dims":
                    args.append(random.choice(u8))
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
