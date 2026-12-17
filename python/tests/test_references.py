"""The Python package against independent references: GUDHI, ripser and
POT, run in the interpreter TDA_REFERENCE_PYTHON names (skipped when it
is unset). The comparisons and tolerances mirror the npm package's
test/python_oracles.test.mjs: diagrams as multisets with a relative
tolerance of 1e-8 (1e-6 against ripser.py, which computes distances in
single precision), distances, landscapes and images to 1e-12 (Wasserstein
against POT's LP to 1e-9)."""

from __future__ import annotations

import json
import math
import os
import subprocess
from pathlib import Path

import numpy as np
import pytest

import topolab_tda as t

REFERENCE = os.environ.get("TDA_REFERENCE_PYTHON")
pytestmark = pytest.mark.skipif(not REFERENCE, reason="TDA_REFERENCE_PYTHON is not set")
WORKER = Path(__file__).resolve().parent / "reference" / "worker.py"


def reference(jobs: list[dict]) -> list:
    out = subprocess.run([REFERENCE, str(WORKER)], input=json.dumps(jobs), capture_output=True, text=True, check=True)  # type: ignore[list-item]
    return json.loads(out.stdout)


def close(a: float, b: float, tol: float, label: str) -> None:
    if b == math.inf:
        assert a == math.inf, label
        return
    assert math.isfinite(a) and abs(a - b) <= tol * max(1.0, abs(b)), f"{label}: {a} != {b}"


def bars_of(d: t.Diagram, lifetime: float = 0.0) -> list[tuple[int, float, float]]:
    out = [(k, float(b), float(e)) for k, p in enumerate(d.pairs) for b, e in p if e - b > lifetime]
    return sorted(out)


def same_bars(ours: list, theirs: list, tol: float, label: str, lifetime: float = 0.0) -> None:
    theirs = sorted((k, b, math.inf if e is None else e) for k, b, e in theirs if e is None or e - b > lifetime)
    assert len(ours) == len(theirs), f"{label}: {len(ours)} bars, reference {len(theirs)}"
    for (k1, b1, e1), (k2, b2, e2) in zip(ours, theirs):
        assert k1 == k2, label
        close(b1, b2, tol, f"{label} birth")
        close(e1, e2, tol, f"{label} death")


CLOUDS = [np.random.default_rng(s).random((n, d)) for s, (n, d) in enumerate([(25, 2), (30, 3), (18, 2), (20, 4)])]


def test_rips_against_gudhi_and_ripser() -> None:
    jobs = []
    for i, x in enumerate(CLOUDS):
        for kind in ("rips_gudhi", "rips_ripser"):
            jobs.append({"kind": kind, "points": x.tolist(), "max_dim": 2 if i % 2 else 1, "coeff": 2 if i < 2 else 3})
    results = reference(jobs)
    for j, job in enumerate(jobs):
        ours = t.rips_persistence(np.asarray(job["points"]), max_dim=job["max_dim"], coeff=job["coeff"])
        # ripser.py computes distances in single precision: 1e-6 there.
        tol = 1e-8 if job["kind"] == "rips_gudhi" else 1e-6
        same_bars(bars_of(ours), results[j], tol, f"{job['kind']} #{j}")


def test_alpha_against_gudhi() -> None:
    clouds = [np.random.default_rng(10 + s).random((20, 3)) for s in range(3)]
    results = reference([{"kind": "alpha", "points": x.tolist()} for x in clouds])
    for i, x in enumerate(clouds):
        same_bars(bars_of(t.alpha_persistence(x), 1e-10), results[i], 1e-8, f"alpha #{i}", lifetime=1e-10)


def test_cubical_against_gudhi() -> None:
    images = [np.random.default_rng(20 + s).random(shape) for s, shape in enumerate([(6, 7), (4, 5, 3), (3, 2, 2, 3)])]
    images.append(np.floor(np.random.default_rng(30).random((8, 8)) * 4))
    jobs = [{"kind": "cubical", "image": im.tolist(), "coeff": 2 if i % 2 == 0 else 3} for i, im in enumerate(images)]
    results = reference(jobs)
    for i, im in enumerate(images):
        same_bars(bars_of(t.cubical_persistence(im, coeff=jobs[i]["coeff"])), results[i], 1e-8, f"cubical #{i}")


def test_distances_against_gudhi_and_pot() -> None:
    rng = np.random.default_rng(40)
    orders = [[1, math.inf], [2, math.inf], [2, 2.0], [3, 1.0]]
    jobs = []
    for n, m in [(5, 7), (0, 4), (12, 9)]:
        a = rng.random((n, 2)) * [1, 0] + rng.random((n, 2)) * [0, 1]
        a[:, 1] += a[:, 0]
        b = rng.random((m, 2))
        b[:, 1] += b[:, 0]
        jobs.append({"kind": "distances", "a": a.tolist(), "b": b.tolist(), "orders": orders})
    results = reference(jobs)
    for j, job in enumerate(jobs):
        a, b = np.asarray(job["a"]).reshape(-1, 2), np.asarray(job["b"]).reshape(-1, 2)
        close(t.diagram_bottleneck(a, b).distance, results[j]["bottleneck"], 1e-12, "bottleneck")
        for k, (q, p) in enumerate(orders):
            ours = t.diagram_wasserstein(a, b, order=q, internal_p=p).distance
            close(ours, results[j]["wasserstein"][k], 1e-12, f"wasserstein q={q} p={p} vs GUDHI")
            close(ours, results[j]["pot"][k], 1e-9, f"wasserstein q={q} p={p} vs POT")


def test_landscapes_and_images_against_gudhi() -> None:
    rng = np.random.default_rng(50)
    jobs = []
    for trial in range(6):
        d = np.column_stack((rng.uniform(-1, 1, 5), rng.uniform(1.1, 3, 5)))
        jobs.append({"kind": "representations", "diagram": d.tolist(), "sigma": 0.3, "power": 1 + trial % 2})
    results = reference(jobs)
    for j, job in enumerate(jobs):
        d = np.asarray(job["diagram"])
        land = t.persistence_landscape(d, grid=np.linspace(-2, 4, 17), layers=4)
        np.testing.assert_allclose(land, results[j]["landscapes"], rtol=0, atol=1e-12)
        image = t.persistence_image(
            d, resolution=(4, 6), bounds={"birth_min": -2, "birth_max": 2, "pers_min": 0, "pers_max": 4}, sigma=0.3, weight_power=job["power"]
        )
        samples = np.zeros((4, 6))
        integrated = np.zeros_like(samples)
        x, y = np.linspace(-2, 2, 7), np.arange(5)
        for b, death in d:
            p = death - b
            weight = p ** job["power"]
            dx, dy = x[:-1] + 1 / 3 - b, y[:-1] + 0.5 - p
            samples += weight * np.exp(-(dx**2 + dy[:, None]**2) / (2 * 0.3**2))
            def areas(edges):
                return np.diff([0.5 * math.erf(t / (0.3 * math.sqrt(2))) for t in edges])
            integrated += weight * np.outer(areas(y - p), areas(x - b))
        np.testing.assert_allclose(samples.reshape(-1), results[j]["image"], rtol=0, atol=1e-12)
        np.testing.assert_allclose(image.values, integrated, rtol=0, atol=1e-12)


def test_alpha_power_cell():
    for shift in (0, 32):
        points = [[shift, shift, shift], [shift + 1, shift, shift]]
        ref, = reference([{"kind": "power_cell", "points": points, "weights": [2, 0]}])
        actual = t.materialize(t.alpha_complex(points, weights=[2, 0]))
        assert [(list(s.vertices), s.filtration) for s in actual] == [(v, f) for v, f in ref]
        assert [f for v, f in ref] == [-2, 0.25, 0.25]
