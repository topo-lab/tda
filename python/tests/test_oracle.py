"""The Python package against the npm package, case by case.

Every case of tests/oracle/record.mjs is run through the Python API and its
outcome compared with the npm package's: results value for value, every
double bit for bit and every typed array with its dtype; refusals by class
(``RangeError`` → ``ValueError``, ``RangeError`` with ``code: 'TOO_LARGE'``
→ ``MemoryError``, ``Error`` → ``RuntimeError``, ``TypeError`` →
``TypeError``) and, for every class but ``TypeError``, by message, the npm
names in snake_case. Lines given by an angle are no exception: both packages
leave the cosine and sine to the Rust crate, and both are checked against
the crate's own barcodes (``test/fixtures/two_parameter_lines``).
"""

from __future__ import annotations

import dataclasses
import json
import math
import re
import struct
from typing import Any

import numpy as np
import pytest

import topolab_tda as t
import topolab_tda.experimental as experimental
import topolab_tda.ladder as ladder
from topolab_tda._check import snake

# ---------------------------------------------------------------------------
# Decoding the record
# ---------------------------------------------------------------------------


def _double(h: str) -> float:
    return struct.unpack(">d", bytes.fromhex(h))[0]


def decode(v: Any) -> Any:
    """A recorded value as Python data: typed arrays as NumPy arrays of the
    same dtype, objects as dicts, numbers exact."""
    if isinstance(v, list):
        return [decode(x) for x in v]
    if isinstance(v, dict):
        if "f" in v and len(v) == 1:
            return _double(v["f"])
        if "f64" in v:
            return np.frombuffer(bytes.fromhex(v["f64"]), dtype=">f8").astype(np.float64)
        if "i32" in v:
            return np.array(v["i32"], dtype=np.int32)
        if "u32" in v:
            return np.array(v["u32"], dtype=np.uint32)
        if "u8" in v:
            return np.array(v["u8"], dtype=np.uint8)
        if "obj" in v:
            return {k: decode(x) for k, x in v["obj"].items()}
        raise AssertionError(f"unknown encoding {v!r}")
    return v


# ---------------------------------------------------------------------------
# npm arguments as Python arguments
# ---------------------------------------------------------------------------


def kwargs(opts: Any) -> dict[str, Any]:
    if opts is None:
        return {}
    return {snake(k): option(k, v) for k, v in opts.items()}


def option(key: str, v: Any) -> Any:
    if key == "bounds" and isinstance(v, dict):
        return {snake(k): x for k, x in v.items()}
    if key == "pair" and isinstance(v, list):
        return tuple(v)
    if key == "resolution" and isinstance(v, list):
        return tuple(v)
    return v


ARRAY_FORM = {"i": 0}


def points(v: Any) -> Any:
    """A point cloud or a distance matrix; every other valid point cloud is
    passed as an ``(n, d)`` array, the others as a ``PointCloud``."""
    if isinstance(v, dict) and "distances" in v:
        return t.DistanceMatrix(distances=v["distances"])
    if isinstance(v, dict) and "coords" in v:
        coords, d = v["coords"], v["d"]
        ARRAY_FORM["i"] += 1
        if ARRAY_FORM["i"] % 2 == 0 and isinstance(d, int) and d > 0 and coords.size and coords.size % d == 0:
            return coords.reshape(-1, d)
        return t.PointCloud(coords=coords, d=d)
    return v


def grid(v: Any) -> Any:
    values, shape = np.asarray(v["values"]), v["shape"]
    if values.size != math.prod(shape):
        # No array holds these values in this shape: the shape alone (the
        # npm package checks it first).
        return np.zeros(shape)
    return values.reshape(shape)


def complex_(v: Any) -> Any:
    if isinstance(v, dict) and "scale" in v:
        return {**v, "scale": snake(v["scale"]) if isinstance(v["scale"], str) else v["scale"]}
    return v


def zigzag_ops(v: Any) -> Any:
    if isinstance(v, dict):
        return t.PackedZigzag(records=v["records"], with_values=v.get("withValues", False))
    out = []
    for op in v:
        if op["type"] == "insert":
            out.append(t.insert_op(op["cell"], op["boundary"], op["dim"], op.get("value")))
        else:
            out.append(t.remove_op(op["cell"], op.get("value")))
    return out


def representatives_input(v: dict[str, Any]) -> Any:
    if "coefficients" in v and "pairIndex" in v:
        return t.RipsRepresentatives(**{snake(k): x for k, x in v.items()})
    if "births" in v and "found" in v:
        dim = v["dim"]
        fields = {snake(k): x for k, x in v.items()}
        fields["volume_vertices"] = fields["volume_vertices"].reshape(-1, dim + 2)
        fields["boundary_vertices"] = fields["boundary_vertices"].reshape(-1, dim + 1)
        return t.VolumeOptimalCycles(**fields)
    return complex_(v)


def snake_keys(v: Any) -> Any:
    """An npm data object (a decoded dict) with its keys in snake_case, as
    the Python functions read a mapping."""
    if isinstance(v, dict):
        return {snake(k): snake_keys(x) for k, x in v.items()}
    return v


def rivet_input(v: Any) -> Any:
    """``parseRivetInput``'s result as a ``RivetInput``."""
    fields = snake_keys(v)
    if fields.get("points") is not None:
        fields["points"] = t.PointCloud(**fields["points"])
    if fields.get("distances") is not None:
        fields["distances"] = t.DistanceMatrix(**fields["distances"])
    return t.RivetInput(**fields)


def arrangement_case(p: Any, lines: Any, full: bool) -> Any:
    """record.mjs's arrangementCase."""
    a = experimental.augmented_arrangement(snake_keys(p))
    out: dict[str, Any] = {"anchors": a.anchors, "cells": a.cells, "templates": a.templates, "barcodes": a.fibered_barcode(lines)}
    if not full:
        a.dispose()
        return out
    out["one"] = a.fibered_barcode(lines[3])
    out["direct"] = t.fibered_barcode(snake_keys(p), lines)
    out["refused"] = outcome_of(lambda: a.fibered_barcode({"point": [0, 0], "direction": [0, 0]}))
    out["disposedBefore"] = a.disposed
    a.dispose()
    a.dispose()
    return {**out, "disposed": a.disposed, "after": outcome_of(lambda: a.fibered_barcode(lines[0]))}


def call(fn: str, args: list[Any]) -> Any:
    a = args
    if fn == "functionRipsPresentation":
        return t.function_rips_presentation(points(a[0]), a[1], **kwargs(a[2] if len(a) > 2 else None))
    if fn == "degreeRipsPresentation":
        return t.degree_rips_presentation(points(a[0]), **kwargs(a[1] if len(a) > 1 else None))
    if fn == "bifiltrationPresentation":
        return t.bifiltration_presentation(snake_keys(a[0]), **kwargs(a[1] if len(a) > 1 else None))
    if fn == "firepPresentation":
        return t.firep_presentation(snake_keys(a[0]), **kwargs(a[1] if len(a) > 1 else None))
    if fn == "bigradedBetti":
        return t.bigraded_betti(a[0])
    if fn == "fiberedBarcode":
        return t.fibered_barcode(a[0], a[1])
    if fn == "fiberedBarcodeAngles":
        return [t.fibered_barcode(a[0], {"point": [-0.25, 0.1], "angle": angle}) for angle in a[1]]
    if fn == "coarsenPresentation":
        return t.coarsen_presentation(a[0], **kwargs(a[1] if len(a) > 1 else None))
    if fn == "parseRivetInput":
        return t.parse_rivet_input(a[0])
    if fn == "rivetPresentation":
        source = rivet_input(a[0]) if isinstance(a[0], dict) else a[0]
        return t.rivet_presentation(source, **kwargs(a[1] if len(a) > 1 else None))
    if fn == "augmentedArrangement":
        return arrangement_case(*a)
    if fn == "nestedAlphaComplex":
        return t.nested_alpha_complex(points(a[0]), **kwargs(a[1]), layer_count=a[2])
    if fn == "colorSubcomplex":
        return t.color_subcomplex(t.Complex(**complex_(a[0])), a[1], a[2])
    if fn == "pointCloud":
        return t.point_cloud(a[0])
    if fn in ("ripsPersistence", "ripsComplex"):
        f = t.rips_persistence if fn == "ripsPersistence" else t.rips_complex
        return f(points(a[0]), **kwargs(a[1] if len(a) > 1 else None))
    if fn == "cubicalPersistence":
        return t.cubical_persistence(grid(a[0]), **kwargs(a[1] if len(a) > 1 else None))
    if fn == "cubicalComplex":
        return t.cubical_complex(grid(a[0]))
    if fn == "persistence":
        return t.persistence(complex_(a[0]), **kwargs(a[1] if len(a) > 1 else None))
    if fn == "volumeOptimalCycles":
        return t.volume_optimal_cycles(complex_(a[0]), **kwargs(a[1]))
    if fn == "zigzagPersistence":
        return t.zigzag_persistence(zigzag_ops(a[0]), **kwargs(a[1] if len(a) > 1 else None))
    if fn in ("bettiNumbers", "bettiCurve"):
        return getattr(t, snake(fn))(a[0], a[1])
    if fn in ("persistenceLandscape", "persistenceImage"):
        return getattr(t, snake(fn))(a[0], **kwargs(a[1]))
    if fn == "diagramBottleneck":
        return t.diagram_bottleneck(a[0], a[1])
    if fn == "diagramWasserstein":
        return t.diagram_wasserstein(a[0], a[1], **kwargs(a[2]))
    if fn == "vineyard":
        return t.vineyard(complex_(a[0]), a[1], **kwargs(a[2] if len(a) > 2 else None))
    if fn == "cubicalVineyard":
        return t.cubical_vineyard([grid(x) for x in a[0]], **kwargs(a[1] if len(a) > 1 else None))
    if fn == "ripsVineyard":
        return t.rips_vineyard([points(x) for x in a[0]], **kwargs(a[1] if len(a) > 1 else None))
    if fn == "materialize":
        return t.materialize(representatives_input(a[0]))
    if fn == "flatten":
        simplices = [t.Simplex(vertices=tuple(s["vertices"]), filtration=s["filtration"]) for s in a[0]]
        return t.flatten(simplices, *(snake(x) for x in a[1:]))
    if fn == "prepareComplex":
        c, opts = a
        p = experimental.prepare_complex(complex_(c))
        out = {"size": p.size, "scale": p.scale, "diagrams": [outcome_of(lambda o=o: p.persistence(**kwargs(o))) for o in opts]}
        p.dispose()
        return {**out, "disposed": p.disposed, "after": outcome_of(p.persistence)}
    if fn == "connectedPersistenceDiagram":
        f, opts, meta = a
        return ladder.connected_persistence_diagram(ladder.interval_approximation(f, **kwargs(opts)), meta=meta)
    if fn in ("intervalApproximation", "decomposeCL4"):
        return getattr(ladder, snake(fn))(a[0], **kwargs(a[1]))
    if fn == "courseRank":
        return ladder.course_rank(a[0], a[1], **kwargs(a[2]))
    if fn == "ripsThinningLadder":
        return ladder.rips_thinning_ladder(points(a[0]), **kwargs(a[1]))
    if fn == "flattenLadderFiltration":
        return ladder.flatten_ladder_filtration(a[0])
    if fn == "intervalName":
        return ladder.interval_name(a[0])
    if fn == "cl4Catalogue":
        return ladder.cl4_catalogue()
    if fn == "clnCatalogue":
        return ladder.cln_catalogue(a[0])
    # The builders: (points, opts).
    name = {"kFoldCoverComplex": "k_fold_cover_complex", "kFoldCoverPersistence": "k_fold_cover_persistence"}.get(fn, snake(fn))
    return getattr(t, name)(points(a[0]), **kwargs(a[1] if len(a) > 1 else None))


# ---------------------------------------------------------------------------
# Python results in the npm package's shape
# ---------------------------------------------------------------------------

#: Fields whose 2-D arrays the npm package returns flat.
FLAT = {
    "pairs", "index_pairs", "matching", "values", "volume_vertices", "boundary_vertices", "generators", "relations",
    "b0", "b1", "b2", "hilbert", "anchors", "grades", "distances",
}
#: Optional fields the npm package leaves out when absent.
OPTIONAL = {
    "complex", "flattened", "representatives", "boxes", "pairs", "grade_offsets", "points", "distances", "values",
    "bifiltration", "firep",
}


def camel(name: str) -> str:
    head, *rest = name.split("_")
    return head + "".join(p[:1].upper() + p[1:] for p in rest)


def npm_shape(v: Any, field: str = "") -> Any:
    if dataclasses.is_dataclass(v) and not isinstance(v, type):
        out = {}
        for f in dataclasses.fields(v):
            x = getattr(v, f.name)
            if x is None and f.name in OPTIONAL:
                continue
            out[camel(f.name)] = camel(x) if f.name == "scale" else npm_shape(x, f.name)
        if isinstance(v, (t.InsertOp, t.RemoveOp)):
            out["type"] = v.type
        return out
    if isinstance(v, np.ndarray):
        if v.ndim >= 2:
            return v.reshape(-1) if field in FLAT else [npm_shape(r, field) for r in v]
        return v
    if isinstance(v, (list, tuple)):
        return [npm_shape(x, field) for x in v]
    if isinstance(v, dict):
        return {k: npm_shape(x, k) for k, x in v.items()}
    return v


# ---------------------------------------------------------------------------
# Comparison
# ---------------------------------------------------------------------------

DTYPES = {np.dtype(np.float64), np.dtype(np.int32), np.dtype(np.uint32), np.dtype(np.uint8)}


def bits(x: float) -> int:
    return struct.unpack(">Q", struct.pack(">d", float(x)))[0]


def same(npm: Any, py: Any, where: str) -> None:
    if isinstance(npm, np.ndarray):
        assert isinstance(py, np.ndarray), f"{where}: an array in npm, {type(py).__name__} in Python"
        assert py.dtype == npm.dtype, f"{where}: dtype {py.dtype}, npm {npm.dtype}"
        assert py.shape == npm.shape, f"{where}: shape {py.shape}, npm {npm.shape}"
        if npm.dtype == np.float64:
            a, b = npm.view(np.uint64), np.ascontiguousarray(py).view(np.uint64)
            diff = np.flatnonzero(a != b)
            assert diff.size == 0, f"{where}[{diff[0]}]: {py[diff[0]]!r}, npm {npm[diff[0]]!r}"
        else:
            assert np.array_equal(npm, py), f"{where}: {py!r}, npm {npm!r}"
        return
    if isinstance(npm, list):
        if isinstance(py, np.ndarray):
            py = py.tolist()
        assert isinstance(py, list), f"{where}: a list in npm, {type(py).__name__} in Python"
        assert len(py) == len(npm), f"{where}: length {len(py)}, npm {len(npm)}"
        for i, (a, b) in enumerate(zip(npm, py)):
            same(a, b, f"{where}[{i}]")
        return
    if isinstance(npm, dict):
        assert isinstance(py, dict), f"{where}: an object in npm, {type(py).__name__} in Python"
        assert set(py) == set(npm), f"{where}: keys {sorted(py)}, npm {sorted(npm)}"
        for k in npm:
            same(npm[k], py[k], f"{where}.{k}")
        return
    if isinstance(npm, bool) or npm is None or isinstance(npm, str):
        assert py == npm and type(py) is type(npm), f"{where}: {py!r}, npm {npm!r}"
        return
    if isinstance(npm, (int, float)):
        assert isinstance(py, (int, float, np.integer, np.floating)) and not isinstance(py, bool), f"{where}: {py!r}, npm {npm!r}"
        assert bits(py) == bits(npm), f"{where}: {py!r}, npm {npm!r}"
        return
    raise AssertionError(f"{where}: cannot compare {npm!r}")


ERRORS = {"RangeError": ValueError, "Error": RuntimeError, "TypeError": TypeError}


def outcome_of(f: Any) -> dict[str, Any]:
    try:
        return {"ok": npm_shape(f())}
    except (ValueError, RuntimeError, TypeError, MemoryError) as e:
        return {"error": e}


def expected_message(npm: str) -> str:
    """The npm message as the Python package words it: names in snake_case,
    the npm package's own identity in the ladder's generator line."""
    return snake(npm)


#: The keys of a composite case that hold nested outcomes.
NESTED = ("diagrams", "after", "refused")


def check(npm: dict[str, Any], py: dict[str, Any], where: str) -> None:
    """``npm``: a decoded outcome, ``{"ok": value}`` or ``{"error": {name,
    message, code}}``."""
    if "error" in npm:
        e = npm["error"]
        expected = MemoryError if e.get("code") == "TOO_LARGE" else ERRORS[e["name"]]
        assert "error" in py, f"{where}: npm refused ({e['name']}: {e['message']}), Python returned {py['ok']!r}"
        got = py["error"]
        assert type(got) is expected, f"{where}: {type(got).__name__}: {got}; npm {e['name']}: {e['message']}"
        if expected is not TypeError:
            assert str(got) == expected_message(e["message"]), f"{where}: message\n  python: {got}\n  npm:    {e['message']}"
        return
    if "error" in py:
        raise AssertionError(f"{where}: Python refused ({type(py['error']).__name__}: {py['error']}), npm returned a result")
    ok, got = npm["ok"], py["ok"]
    if isinstance(ok, dict) and "after" in ok:
        # prepareComplex and augmentedArrangement: nested outcomes.
        same({k: v for k, v in ok.items() if k not in NESTED}, {k: v for k, v in got.items() if k not in NESTED}, where)
        assert {k for k in NESTED if k in ok} == {k for k in NESTED if k in got}, f"{where}: nested outcomes"
        for i, (a, b) in enumerate(zip(ok.get("diagrams", []), got.get("diagrams", []), strict=True)):
            check(a, b, f"{where}.diagrams[{i}]")
        for k in ("after", "refused"):
            if k in ok:
                check(ok[k], got[k], f"{where}.{k}")
        return
    same(ok, got, where)


def test_case(case: dict[str, Any]) -> None:
    args = decode(case["args"])
    py = outcome_of(lambda: call(case["fn"], args))
    if case["fn"] == "prepareComplex" and "ok" in py:
        py["ok"] = {**py["ok"], "scale": camel(py["ok"]["scale"])}
    o = case["outcome"]
    npm = {"ok": decode(o["ok"])} if "ok" in o else {"error": o["error"]}
    check(npm, py, case["id"])


def test_record_has_every_function() -> None:
    """Every function of the npm package's API that the Python package covers
    has at least one case with a result and, where it can refuse a value,
    one with a refusal."""
    from conftest import _dist, _required, oracle

    if not (_dist() / "index.js").is_file() and not _required():
        pytest.skip(f"the npm package is not built at {_dist()} (the oracle runs it; set TDA_DIST)")
    cases = oracle()["cases"]
    covered = {c["fn"] for c in cases if "ok" in c["outcome"]}
    expected = {
        "pointCloud", "ripsPersistence", "cubicalPersistence", "cubicalComplex", "persistence", "ripsComplex",
        "cechComplex", "cechPersistence", "delaunayCechComplex", "alphaComplex", "alphaPersistence",
        "chromaticAlphaComplex", "colorSubcomplex", "nestedAlphaComplex", "coupledAlphaComplex", "witnessComplex", "kFoldCoverComplex", "kFoldCoverPersistence", "ellipsoids",
        "ellipsoidRipsComplex", "ellipsoidRipsPersistence", "ellipsoidCechComplex", "ellipsoidCechPersistence",
        "wings", "wingComplex", "wingPersistence", "boxFiltration", "boxFiltrationPersistence", "zigzagPersistence",
        "volumeOptimalCycles", "bettiNumbers", "bettiCurve", "persistenceLandscape", "persistenceImage",
        "diagramBottleneck", "diagramWasserstein", "vineyard", "cubicalVineyard", "ripsVineyard", "materialize",
        "flatten", "prepareComplex", "ripsThinningLadder", "flattenLadderFiltration", "intervalName",
        "intervalApproximation", "decomposeCL4", "courseRank", "cl4Catalogue", "clnCatalogue",
        "connectedPersistenceDiagram", "functionRipsPresentation", "degreeRipsPresentation", "bifiltrationPresentation",
        "bigradedBetti", "fiberedBarcode", "coarsenPresentation", "firepPresentation", "parseRivetInput",
        "rivetPresentation", "augmentedArrangement",
    }
    assert expected <= covered, sorted(expected - covered)
    assert re.match(r"^\d+\.\d+\.\d+", oracle()["version"])
    assert not math.isnan(1.0)


def test_the_arrangement_answers_as_fibered_barcode() -> None:
    """The augmented arrangement's barcodes are ``fibered_barcode``'s, bit
    for bit, on lines of every kind (generic angles included: both read the
    same direction)."""
    rng = np.random.default_rng(7)
    clouds = [rng.random((12, 2)), rng.random((10, 3)), np.c_[np.cos(np.arange(14) / 14 * 2 * np.pi), np.sin(np.arange(14) / 14 * 2 * np.pi)]]
    presentations = [t.function_rips_presentation(c, np.floor(rng.random(len(c)) * 6) / 3) for c in clouds]
    presentations.append(t.degree_rips_presentation(clouds[0]))
    presentations.append(t.coarsen_presentation(presentations[0], xbins=3, ybins=4))
    lines: list[Any] = [t.SliceLine(point=(float(x), float(y)), angle=float(a)) for x, y, a in rng.random((30, 3)) * [2, 2, 90] - [1, 1, 0]]
    lines += [{"point": (float(x), float(y)), "direction": (float(u), float(v))} for x, y, u, v in rng.random((30, 4)) * [2, 2, 1, 1] - [1, 1, 0, 0]]
    lines += [{"point": (0.0, 0.0), "angle": a} for a in (0, 45, 90)]
    for p in presentations:
        direct = t.fibered_barcode(p, lines)
        with experimental.augmented_arrangement(p) as a:
            assert a.anchors.shape == (a.anchors.shape[0], 2)
            assert a.cells >= 1 and a.templates >= 1
            for i, (x, y) in enumerate(zip(direct, a.fibered_barcode(lines), strict=True)):
                assert x.point == y.point and x.direction == y.direction
                same(x.pairs, y.pairs, f"line {i}")



def test_lines_are_the_rust_crates() -> None:
    """``fibered_barcode`` and the augmented arrangement along lines given
    by an angle or a direction return the barcodes and the lines of the Rust
    crate's ``Line::from_angle`` and ``Line::new``, bit for bit
    (``test/fixtures/two_parameter_lines/lines.json``, written by
    ``rust/tda-core/tests/two_parameter_lines.rs``)."""
    from conftest import repository_file

    fixture = json.loads(repository_file("test/fixtures/two_parameter_lines/lines.json").read_text())
    assert fixture["format"] == "tda-wasm two-parameter lines, format 1"
    lines: list[Any] = []
    for line in fixture["lines"]:
        point = tuple(_double(h) for h in line["point"])
        if "angle" in line:
            lines.append(t.SliceLine(point=point, angle=_double(line["angle"])))  # type: ignore[arg-type]
        else:
            lines.append({"point": point, "direction": tuple(_double(h) for h in line["direction"])})
    built = [[_double(h) for h in line] for line in fixture["built"]]

    def agree(barcodes: Any, expected: list[list[str]], where: str) -> None:
        for i, b in enumerate(barcodes):
            assert [struct.pack(">d", v).hex() for v in b.pairs.ravel()] == expected[i], f"{where}, line {i}"
            assert bits(b.point[0]) == bits(built[i][0]) and bits(b.point[1]) == bits(built[i][1]), f"{where}, line {i}"
            assert [bits(v) for v in b.direction] == [bits(v) for v in built[i][2:]], f"{where}, line {i}"

    for p in fixture["presentations"]:
        presentation = {
            "xs": np.array([_double(h) for h in p["xs"]]),
            "ys": np.array([_double(h) for h in p["ys"]]),
            "generators": np.array(p["generators"], dtype=np.uint32),
            "relations": np.array(p["relations"], dtype=np.uint32),
            "offsets": np.array(p["offsets"], dtype=np.uint32),
            "rows": np.array(p["rows"], dtype=np.uint32),
        }
        agree(t.fibered_barcode(presentation, lines), p["barcodes"], p["name"])
        with experimental.augmented_arrangement(presentation) as a:
            agree(a.fibered_barcode(lines), p["barcodes"], f"{p['name']}, arrangement")
