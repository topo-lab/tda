"""Boundary cases for the Python array and option adapters."""

from dataclasses import asdict, replace

import numpy as np
import pytest

import topolab_tda as t
from topolab_tda import _args, _check, experimental, ladder


SQUARE = [[0, 0], [1, 0], [1, 1], [0, 1]]


def test_strided_point_cloud_round_trip():
    rows = np.arange(24, dtype=np.int16).reshape(4, 6)[::-1, ::2]
    cloud = t.point_cloud(rows)
    assert cloud.d == 3
    assert cloud.coords.dtype == np.float64 and cloud.coords.flags.c_contiguous
    np.testing.assert_array_equal(cloud.array, rows)
    assert t.version() == t.__version__ == ladder.version()


@pytest.mark.parametrize(
    "rows, error, message",
    [
        (np.empty((0, 2)), ValueError, "at least one point"),
        (np.empty((1, 0)), ValueError, "at least one coordinate"),
        (1, TypeError, "sequence of rows"),
        ([0], TypeError, "sequence of numbers"),
        ([[0], None], TypeError, r"rows\[1\]"),
        ([[0], ["x"]], TypeError, r"rows\[1\]\[0\]"),
    ],
)
def test_point_cloud_refusals(rows, error, message):
    with pytest.raises(error, match=message):
        t.point_cloud(rows)


def test_complex_tuples_and_nested_buffers():
    flat = t.flatten([([0], 0), ([1], 0), ([0, 1], 2)])
    arrays = {key: value.reshape(1, -1) for key, value in asdict(flat).items() if key != "scale"}
    assert [asdict(s) for s in t.materialize(arrays)] == [asdict(s) for s in t.materialize(flat)]
    with pytest.raises(ValueError, match="non-decreasing"):
        t.materialize({**arrays, "offsets": [0, 2, 1, 4]})
    with pytest.raises(TypeError, match="array of numbers"):
        t.persistence({**arrays, "vertices": np.array([0, 1, 0, 1], dtype=object)})


@pytest.mark.parametrize(
    "bad, field",
    [
        ("a", "simplices"),
        ([(1, 0)], "vertices"),
        ([(["x"], 0)], "vertices"),
        ([([1], "x")], "filtration"),
    ],
)
def test_flatten_refuses_bad_fields(bad, field):
    with pytest.raises(TypeError, match=field):
        t.flatten(bad)


class UnreadableArray:
    """A lazy array whose conversion fails before NumPy has a dtype."""

    ndim = 1

    def __len__(self):
        return 1

    def __array__(self, *args, **kwargs):
        raise ValueError("no backing storage")


def test_array_conversion_errors_identify_the_argument():
    bad = UnreadableArray()
    diagram = t.rips_persistence(SQUARE)
    p = asdict(t.function_rips_presentation(SQUARE, [0, 1, 1, 0]))
    for call, name in [
        (lambda: t.rips_persistence(bad), "point cloud"),
        (lambda: t.cubical_persistence(bad), "numbers"),
        (lambda: t.diagram_bottleneck(bad, []), "numbers"),
        (lambda: t.betti_curve(diagram, bad), "grid"),
        (lambda: t.persistence(dict(vertices=bad, offsets=[0], filtrations=[])), "vertices"),
        (lambda: experimental.augmented_arrangement({**p, "xs": bad}), "xs"),
        (lambda: experimental.augmented_arrangement({**p, "rows": bad}), "rows"),
    ]:
        with pytest.raises(TypeError, match=name) as exc:
            call()
        assert isinstance(exc.value.__cause__, ValueError)


def test_array_shapes_and_dtypes():
    diagram = t.rips_persistence(SQUARE)
    np.testing.assert_array_equal(t.betti_curve(diagram, [[0, 1]]), t.betti_curve(diagram, [0, 1]))
    with pytest.raises(TypeError, match="grid"):
        t.betti_curve(diagram, 1.0)
    with pytest.raises(ValueError, match="shape"):
        t.diagram_bottleneck([[0, 1, 2]], [])
    with pytest.raises(TypeError, match="pairs"):
        t.diagram_bottleneck(5, [])
    p = t.function_rips_presentation(SQUARE, [0, 1, 1, 0])
    with pytest.raises(TypeError, match="rows"):
        experimental.augmented_arrangement(replace(p, rows=np.array([0, 1], dtype=object)))
    with pytest.raises(TypeError, match="colors"):
        t.coupled_alpha_complex(SQUARE, colors=None)
    with pytest.raises(TypeError, match=r"colors\[2\]"):
        t.coupled_alpha_complex(SQUARE, colors=[0, 1, "0", 1])


def test_overflowing_bounding_box_with_finite_pair_distances():
    # The squared diagonal is 2e308, but opposite tips are only 1e154 apart.
    a = 5e153
    cloud = [[a, 0], [-a, 0], [0, a], [0, -a]]
    c = t.rips_complex(cloud, max_edge_length=1)
    assert len(t.materialize(c)) == 4


def test_coefficients_and_persistence_defaults():
    for p in [None, 17, 29]:
        result = t.rips_persistence(SQUARE, coeff=p, min_persistence=None)
        assert result.coeff == (2 if p is None else p)
        np.testing.assert_allclose(result.pairs[1], [[1, np.sqrt(2)]])
    with pytest.raises(ValueError, match="prime"):
        t.rips_persistence(SQUARE, coeff=25)
    assert not _check._is_prime(1)


def test_numeric_error_format_and_passthrough():
    for v, text in [(True, "true"), (np.bool_(False), "false"), (1e-7, "1e-7"), (-1.25e21, "-1.25e+21")]:
        assert _check.js_number(v) == text
    assert _check.not_nan(-np.inf, "cutoff") == -np.inf
    with pytest.raises(ValueError, match="cutoff"):
        _check.not_nan(np.nan, "cutoff")
    with pytest.raises(ValueError, match="bad_radius"):
        _args.engine_call("alpha_complex", _check.range_error, "badRadius")
    original = ValueError(23)
    assert _check.renamed(original, "rips_complex") is original
    assert original.args == (23,)


def test_persistence_image_options():
    with pytest.raises(TypeError, match="resolution"):
        t.persistence_image([[0, 1]], resolution=np.bool_(True))
    with pytest.raises(TypeError, match="bounds.extra"):
        t.persistence_image([[0, 1]], resolution=2, bounds={"extra": 1})
    bounds = t.ImageBounds(birth_min=0, birth_max=2, pers_min=0, pers_max=2)
    image = t.persistence_image([[1, 2]], resolution=1, bounds=bounds)
    np.testing.assert_array_equal(image.values, [[1.0]])


def test_zigzag_tags_and_malformed_operations():
    insert = t.InsertOp(cell=1, boundary=(), dim=0)
    remove = t.RemoveOp(cell=1)
    assert (insert.type, remove.type) == ("insert", "remove")
    with pytest.raises(TypeError, match="sequence"):
        t.zigzag_persistence("insert")
    with pytest.raises(ValueError, match="cell"):
        t.zigzag_persistence([replace(insert, cell=1.5)])
    with pytest.raises(ValueError, match="at least one operation"):
        t.zigzag_persistence(t.PackedZigzag(records=np.empty(0)))
    with pytest.raises(TypeError, match="with_values"):
        t.zigzag_persistence(t.PackedZigzag(records=np.empty(0), with_values=1))
    with pytest.raises(TypeError, match="birth, death"):
        t.volume_optimal_cycles(t.flatten([([0], 0)]), dim=0, pair=[0])


@pytest.mark.parametrize(
    "request_value, option",
    [
        ("cycles", "representatives"),
        ({"extra": 1}, "extra"),
        ({"kind": 1}, "kind"),
        ({"dims": "0"}, "dims"),
    ],
)
def test_rips_representative_options(request_value, option):
    with pytest.raises(TypeError, match=option):
        t.rips_persistence(SQUARE, representatives=request_value)


@pytest.mark.parametrize(
    "rep, field",
    [
        (1, "representatives"),
        ({"extra": 1}, "extra"),
        ({}, "times"),
        ({"times": [0], "dims": "0"}, "dims"),
    ],
)
def test_vineyard_representative_options(rep, field):
    with pytest.raises(TypeError, match=field):
        t.rips_vineyard([SQUARE, SQUARE], representatives=rep)


def test_vineyard_frames_and_experimental_handle_state():
    with pytest.raises(TypeError, match="sequence"):
        t.rips_vineyard("frames")
    with experimental.prepare_complex(t.flatten([([0], 0)])) as prepared:
        assert "1 simplices" in repr(prepared)
    assert "disposed" in repr(prepared)
    p = t.function_rips_presentation(SQUARE + [[0.5, 0.5]], [0, 0, 0, 0, 1])
    with experimental.augmented_arrangement(p) as arrangement:
        assert f"{arrangement.cells} cells" in repr(arrangement)
    assert "disposed" in repr(arrangement)


def test_ladder_filtration_and_interval_shapes():
    for value, name in [({}, "simplices"), ({"simplices": [None]}, "vertex ids"), ({"simplices": [["0"]]}, "number")]:
        with pytest.raises(TypeError, match=name):
            ladder.flatten_ladder_filtration({"n": 2, **value})
    assert ladder.interval_name({"upper": (1, 2)}) == "[1,2]_2"
    with pytest.raises(TypeError, match="last"):
        ladder.interval_name({"lower": [1]})
    with pytest.raises(TypeError, match="labels"):
        ladder.course_rank(dict(n=2, simplices=[[0]], lower=[1], upper=[1]), None, dim=0)


def test_connected_diagram_checks_intervals_counts_and_metadata():
    f = dict(n=2, simplices=[[0]], lower=[1], upper=[1])
    a = ladder.interval_approximation(f, dim=0)
    meta = dict(title="Single vertex", provenance="Test filtration")
    for value, error, field in [
        (None, TypeError, "approximation"),
        (replace(a, delta_tilde=a.delta_tilde.astype(np.int64)), TypeError, "int32"),
        (replace(a, delta_tilde=a.delta_tilde[:-1]), ValueError, "per interval"),
        (replace(a, intervals=({"upper": (1, 3)}, *a.intervals[1:])), ValueError, "leaves CL"),
    ]:
        with pytest.raises(error, match=field):
            ladder.connected_persistence_diagram(value, meta=meta)
    for data, field in [
        (None, "mapping"),
        ({"bad": 1}, "unknown"),
        ({"title": 1}, "title"),
        ({**meta, "synthetic": 1}, "synthetic"),
        ({**meta, "rows": []}, "rows"),
    ]:
        with pytest.raises(TypeError, match=field):
            ladder.connected_persistence_diagram(a, meta=data)


@pytest.mark.parametrize(
    "lengths, error, message",
    [
        (None, TypeError, "array"),
        (["1"], TypeError, "number"),
        ([np.inf], ValueError, "finite"),
        ([-1], ValueError, "non-negative"),
    ],
)
def test_thinning_requires_finite_nonnegative_lengths(lengths, error, message):
    with pytest.raises(error, match=message):
        ladder.rips_thinning_model(SQUARE, keep=[True] * 4, edge_lengths=lengths)


def test_thinning_requires_an_array_mask():
    with pytest.raises(TypeError, match="keep"):
        ladder.rips_thinning_model(SQUARE, keep=True, edge_lengths=[1])


def test_adams_gaussian_pixel():
    bounds = t.ImageBounds(birth_min=-0.5, birth_max=0.5, pers_min=0.5, pers_max=1.5)
    image = t.persistence_image([[0, 1], [0, 0], [0, np.inf]], resolution=1, bounds=bounds, sigma=1, weight_power=0)
    np.testing.assert_allclose(image.values, [[0.1466314963084118]], rtol=0, atol=1e-15)
