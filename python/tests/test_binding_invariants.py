"""The Python adapter must reject inconsistent results from a native module."""

from pathlib import Path
import subprocess
import sys

import numpy as np
import pytest

import topolab_tda as t
from topolab_tda import _complex, _native, ladder


def test_empty_result_has_a_valid_csr_sentinel():
    result = _complex._persistence_of(
        {"pairs": None, "simplices": None},
        "radius",
        _complex._Fused(2, True, 0),
        1,
        lambda arrays, _: _complex._complex_of(arrays, "radius"),
    )
    assert len(result.pairs) == 2 and all(p.shape == (0, 2) for p in result.pairs)
    c = result.complex
    assert c.scale == "radius" and t.materialize(c) == []
    assert c.offsets.tolist() == [0]
    assert (c.vertices.dtype, c.offsets.dtype, c.filtrations.dtype) == (np.int32, np.uint32, np.float64)


@pytest.mark.parametrize("code", [-1, 0.5, 4])
def test_unknown_normal_codes_are_not_used_as_indices(monkeypatch, code):
    original = _native.wing_geometry

    def invalid_code(*args):
        geometry = original(*args).copy()
        geometry[4] = code
        return geometry

    monkeypatch.setattr(_native, "wing_geometry", invalid_code)
    with pytest.raises(RuntimeError, match="unknown normal provenance"):
        t.wings([[0, 0], [1, 0], [0, 1]], q=0.5, theta=1, normals=2)


def test_decomposition_must_not_silently_drop_a_padded_summand(monkeypatch):
    original = _native.ladder_decompose_cl4

    def wrong_column(n, *args):
        ranks, counts = original(n, *args)
        valid = {x.cl4_index for x in ladder.cln_catalogue(n)}
        counts = counts.copy()
        padded = next(i for i in range(len(counts)) if i not in valid)
        counts[padded] += 1
        return ranks, counts

    monkeypatch.setattr(_native, "ladder_decompose_cl4", wrong_column)
    with pytest.raises(RuntimeError, match="padded columns"):
        ladder.decompose_cl4(dict(n=2, simplices=[[0]], lower=[1], upper=[1]), dim=0)


def test_optimized_import_without_docstrings():
    subprocess.run([sys.executable, "-OO", str(Path(__file__).resolve())], check=True)


if __name__ == "__main__":
    # Assertions are disabled with -OO. Check both sets of docstring decorators
    # and a numerical result explicitly in the fresh interpreter.
    if t.cech_persistence.__doc__ is not None or t.rips_vineyard.__doc__ is not None:
        raise RuntimeError("the optimized interpreter retained function docstrings")
    d = t.cech_persistence([[0], [2]], max_radius=2)
    if d.pairs[0].tolist() != [[0.0, 1.0], [0.0, np.inf]]:
        raise RuntimeError("incorrect two-point diagram")
