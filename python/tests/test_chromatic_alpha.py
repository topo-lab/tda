"""Run the Rust and WebAssembly reference corpus through the installed wheel."""

import json
import math
from pathlib import Path

import numpy as np
import pytest
import topolab_tda as tda

ROOT = Path(__file__).resolve().parents[2]
CORPUS = ROOT / "test/fixtures/chromatic_alpha/cases.json"
CASES = json.loads(CORPUS.read_text())


def values(k, ids=None):
    return {
        tuple(k.vertices[k.offsets[i] : k.offsets[i + 1]]): k.filtrations[i]
        for i in (range(len(k.filtrations)) if ids is None else ids)
    }


def compare(a, b):
    assert a.keys() == b.keys()
    for s, v in a.items():
        assert math.isclose(v, b[s], rel_tol=2**-44), (s, v, b[s])


def ranks(target, source, r, upper):
    # The two-step filtration gives the source at 0 and the target at 1.
    diagram = tda.persistence(
        tda.flatten(
            [
                (s, 0 if source.get(s, math.inf) <= r else 1)
                for s, v in target.items()
                if v <= upper
            ]
        )
    )
    image, betti = [0] * 3, [0] * 3
    for d, pairs in enumerate(diagram.pairs[:3]):
        at_zero = pairs[pairs[:, 0] == 0]
        betti[d] = len(at_zero)
        image[d] = np.isinf(at_zero[:, 1]).sum()
    return image, betti


@pytest.mark.parametrize("cloud", CASES, ids=lambda c: c["name"])
def test_chromatic_oracles(cloud):
    p, colors = np.asarray(cloud["points"]), np.asarray(cloud["colors"])
    k = tda.chromatic_alpha_complex(p, colors=colors)
    assert isinstance(k, tda.Complex)
    full = values(k)
    compare(full, {tuple(s): v for s, v in cloud["simplices"]})
    repeat = tda.chromatic_alpha_complex(p, colors=colors)
    for key in ("vertices", "offsets", "filtrations"):
        np.testing.assert_array_equal(getattr(k, key), getattr(repeat, key))
    layers = 2 * colors + 1
    nested = tda.chromatic_alpha_complex(p, colors=layers, layers=layers.max() + 2)
    assert isinstance(nested, tda.ChromaticAlphaLayers)
    assert values(nested.complex) == full
    for j, row in enumerate(nested.rows):
        np.testing.assert_array_equal(
            row, tda.chromatic_subcomplex_indices(k, layers, layers[layers <= j])
        )
        if j % 2 == 0:
            np.testing.assert_array_equal(row, [] if j == 0 else nested.rows[j - 1])
    rows = {}
    for selected, r, upper, image, betti in cloud["probes"]:
        selection = tuple(selected)
        if selection not in rows:
            row = values(k, tda.chromatic_subcomplex_indices(k, colors, selected))
            ids = np.flatnonzero(np.isin(colors, selected))
            sub = values(tda.chromatic_alpha_complex(p[ids], colors=colors[ids]))
            compare({tuple(ids[i] for i in s): v for s, v in sub.items()}, row)
            rows[selection] = row
        assert ranks(full, rows[selection], r, upper) == (image, betti)


@pytest.mark.parametrize(
    "cloud",
    [c for c in CASES if c["kind"] == "generic" and max(c["colors"]) == 1],
    ids=lambda c: c["name"],
)
def test_coupled_encodings(cloud):
    points, colors = np.asarray(cloud["points"]), np.asarray(cloud["colors"])
    subset_x = points[colors == 0]
    for mode in ("subset-x-and-all-points", "subset-x-and-complement"):
        p = np.vstack((subset_x, points)) if mode == "subset-x-and-all-points" else points
        labels = [0] * len(subset_x) + [1] * len(points) if mode == "subset-x-and-all-points" else colors
        k = tda.coupled_alpha_complex(points, colors=colors, encoding=mode)
        full = values(k)
        assert full == values(tda.chromatic_alpha_complex(p, colors=labels))
        row = values(k, tda.chromatic_subcomplex_indices(k, labels, [0]))
        for sel, r, upper, image, betti in cloud["probes"]:
            if sel == [0]:
                assert ranks(full, row, r, upper) == (image, betti)


@pytest.mark.parametrize(
    "d,coords,colors,message",
    [
        (2, [0] * 10, range(5), "2D supports at most 4"),
        (3, [0] * 12, range(4), "3D supports at most 3"),
        (2, [], [], "positive whole number"),
        (2, [1, 2], [], "one colour per point"),
        (2, [math.nan, 0], [0], "finite"),
        (3, [0, 0, math.inf], [0], "finite"),
        (1, [0], [0], "2 or 3"),
        (4, [0] * 4, [0], "2 or 3"),
        (2, [-1e308, 0, 1e308, 0], [0, 1], "squared radius overflows"),
    ],
)
def test_invalid_chromatic_inputs(d, coords, colors, message):
    with pytest.raises((RuntimeError, ValueError), match=message):
        tda.chromatic_alpha_complex(
            tda.PointCloud(coords=np.array(coords, dtype=float), d=d), colors=colors
        )


def test_nested_labels_are_checked_before_construction():
    with pytest.raises(ValueError, match="layer index outside layer count"):
        tda.chromatic_alpha_complex([[-1e308, 0], [1e308, 0]], colors=[0, 1], layers=1)


def test_planar_boundary_and_full_tetrahedron():
    p = [[0, 0], [1, 0], [0, 1], [1, 1]]
    k = values(tda.chromatic_alpha_complex(p, colors=[0, 1, 2, 3]))
    assert ranks(k, {s: v for s, v in k.items() if len(s) < 4}, 1, 1) == (
        [1, 0, 0],
        [1, 0, 1],
    )
    with pytest.raises(ValueError, match="encoding"):
        tda.coupled_alpha_complex(p, colors=[0, 1, 0, 1], encoding="bad")


def test_runnable_examples():
    import subprocess
    import sys

    result = subprocess.check_output(
        [sys.executable, ROOT / "python/examples/chromatic_alpha.py"], text=True
    )
    expected = json.loads(
        (ROOT / "test/fixtures/chromatic_alpha/examples.json").read_text()
    )
    assert json.loads(result) == expected


def test_subnormal_births_finite_cutoff_and_empty_or_full_subset_x():
    for dim in (2, 3):
        for build in (tda.chromatic_alpha_complex, tda.coupled_alpha_complex):
            for x, birth in [(2.0**-536, math.ulp(0.0)), (0., 0.)]:
                k = build([[0.] * dim, [x] + [0.] * (dim-1)], colors=[0, 1], max_squared_radius=birth)
                assert k.filtrations.tolist() == [0, 0, birth]
            for x, msg in [(2.0**-539, "rounds to zero"), (1e308, "overflows")]:
                for opts in ({}, {"max_squared_radius": 0.}, {"max_simplex_dim": 0}):
                    with pytest.raises(ValueError, match=msg + ".*rescale the points"):
                        build([[0.] * dim, [x] + [0.] * (dim-1)], colors=[0, 1], **opts)
    a = [[0, 0], [1, 2]]
    for colors in ([0, 0], [1, 1]):
        s = [p for p, c in zip(a, colors) if c == 0]
        all_points = tda.coupled_alpha_complex(a, colors=colors, encoding="subset-x-and-all-points")
        assert values(all_points) == values(
            tda.chromatic_alpha_complex(s + a, colors=[0] * len(s) + [1, 1])
        )


@pytest.mark.parametrize("encoding", ["pair", "partition"])
def test_rejects_former_encoding_values(encoding):
    with pytest.raises(ValueError, match="encoding must be subset-x-and-complement or subset-x-and-all-points"):
        tda.coupled_alpha_complex([[0, 0]], colors=[0], encoding=encoding)


def test_restriction_needs_a_colour_for_each_vertex_and_preserves_empty_dtype():
    k = tda.chromatic_alpha_complex([[0, 0], [1, 0]], colors=[0, 1])
    with pytest.raises(ValueError, match="missing vertex colour"):
        tda.chromatic_subcomplex_indices(k, [0], [0])
    empty = tda.Complex(vertices=k.vertices[:0], offsets=k.offsets[:1], filtrations=k.filtrations[:0])
    indices = tda.chromatic_subcomplex_indices(empty, [], [])
    assert indices.shape == (0,)
    assert indices.dtype == np.uint32


def test_native_colour_and_skeleton_validation():
    from topolab_tda import _native

    def build(colour, cap):
        return _native.chromatic_alpha_complex(
            np.zeros(2), 2, np.array([float(colour)]), np.inf, cap, False
        )

    for value in (-1, 1.5, 2**32, np.nan):
        with pytest.raises(ValueError, match="unsigned 32-bit integers"):
            build(value, 1)
    with pytest.raises(ValueError, match="negative simplex dimension"):
        build(0, -1)
    assert build(2**32 - 1, 0)[0].tolist() == [0]
