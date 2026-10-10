#!/usr/bin/env python3
"""Python-oracle fixtures for the Rust persistence core (test/rust_core*.test.mjs).

Writes test/fixtures/rust_core/oracles.json: inputs plus the diagrams that
GUDHI, ripser.py and CubicalRipser compute for them. Run with the oracle
environment (gudhi 3.12, ripser 0.6.15, cripser 0.0.34, numpy 2.x):

    python scripts/generate_rust_core_fixtures.py

Conventions, so the Node test can compare exactly:

* Rips inputs go to GUDHI as distance matrices computed here in GUDHI's
  order (diff = a - b; sum += diff * diff over the coordinates; sqrt), with
  elementwise numpy operations that never fuse into FMA. The engine computes
  the same doubles from the points; a native GUDHI build may contract the
  sum into fused multiply-adds and differ in the last bit.
* GUDHI diagrams are exact doubles (JSON numbers round-trip). ripser.py
  works in float32; the test compares it against Math.fround of the engine.
* Essential classes have death null.
* CubicalRipser 0.0.34 is used through its two modules: `tcripser.computePH`
  for the T-construction and `cripser.computePH` for the V-construction.
  Observed with 0.0.34: `cripser.computePH` on the one-row image
  [[0, 2, 1, 3, 0.5]] returns only (0, inf), where GUDHI's
  `CubicalComplex(vertices=...)` also gives (0.5, 3) and (1, 2); so the
  one-row fixture has no `cripser` V oracle (`tcripser` agrees with GUDHI on
  it).
"""
import json
import pathlib
import sys

import numpy as np
import gudhi
import ripser
import cripser
import tcripser

OUT = pathlib.Path(__file__).resolve().parent.parent / "test" / "fixtures" / "rust_core" / "oracles.json"
rng = np.random.default_rng(20261004)


def gudhi_order_distances(x):
    n, dim = x.shape
    s = np.zeros((n, n))
    for k in range(dim):
        t = x[:, None, k] - x[None, :, k]
        s = s + t * t
    return np.sqrt(s)


def pairs_list(pairs):
    out = []
    for d, b, e in pairs:
        out.append([int(d), float(b), None if not np.isfinite(e) else float(e)])
    out.sort(key=lambda p: (p[0], p[1], float("inf") if p[2] is None else p[2]))
    return out


def gudhi_rips(dm, threshold, maxdim, p):
    n = dm.shape[0]
    lower = [[float(dm[i, j]) for j in range(i)] for i in range(n)]
    rc = gudhi.RipsComplex(distance_matrix=lower, max_edge_length=threshold)
    st = rc.create_simplex_tree(max_dimension=maxdim + 1)
    st.compute_persistence(homology_coeff_field=p, persistence_dim_max=True)
    pairs = []
    for d in range(maxdim + 1):
        for b, e in st.persistence_intervals_in_dimension(d):
            pairs.append((d, b, e))
    return pairs_list(pairs)


def ripser_py(dm, threshold, maxdim, p):
    res = ripser.ripser(dm, distance_matrix=True, maxdim=maxdim, thresh=threshold, coeff=p)
    pairs = []
    for d, dg in enumerate(res["dgms"]):
        for b, e in dg:
            if e > b or not np.isfinite(e):
                pairs.append((d, b, e))
    return pairs_list(pairs)


def rips_case(name, points=None, matrix=None, threshold=np.inf, maxdim=1, modulus=2, with_ripser=True):
    if points is not None:
        dm = gudhi_order_distances(points)
    else:
        dm = matrix
    case = {
        "name": name,
        "kind": "rips",
        "threshold": None if not np.isfinite(threshold) else float(threshold),
        "maxDim": maxdim,
        "modulus": modulus,
        "gudhi": gudhi_rips(dm, threshold, maxdim, modulus),
    }
    if points is not None:
        case["dimension"] = int(points.shape[1])
        case["points"] = [float(v) for v in points.ravel()]
    else:
        case["numPoints"] = int(matrix.shape[0])
        case["matrix"] = [None if not np.isfinite(v) else float(v) for v in matrix.ravel()]
    if with_ripser:
        case["ripser"] = ripser_py(dm, threshold, maxdim, modulus)
    return case


def gudhi_cubical(img, vertices=False):
    cc = gudhi.CubicalComplex(vertices=img) if vertices else gudhi.CubicalComplex(top_dimensional_cells=img)
    cc.compute_persistence(homology_coeff_field=2)
    pairs = []
    for d in range(img.ndim + 1):
        for b, e in cc.persistence_intervals_in_dimension(d):
            pairs.append((d, b, e))
    return pairs_list(pairs)


def cubicalripser(module, img):
    ph = module.computePH(img, maxdim=img.ndim - 1)
    pairs = []
    for row in ph:
        d, b, e = int(row[0]), float(row[1]), float(row[2])
        e = np.inf if e >= 1e300 else e
        if e > b:
            pairs.append((d, b, e))
    return pairs_list(pairs)


def cubical_case(name, img, with_v=True, with_cripser=True):
    # `values` is the image in C order (x fastest) and `extents` lists the
    # axes fastest first, img.shape reversed; the package's `shape` is
    # img.shape itself (NumPy's order), so a test passes
    # `{ values, shape: [...extents].reverse() }`. The diagram does not depend
    # on how GUDHI orders the axes (axis permutations are isomorphisms of the
    # grid).
    case = {
        "name": name,
        "kind": "cubical",
        "extents": [int(s) for s in img.shape[::-1]],
        "values": [float(v) for v in img.ravel()],
        "gudhiT": gudhi_cubical(img),
        "tcripserT": cubicalripser(tcripser, img),
    }
    if with_v:
        case["gudhiV"] = gudhi_cubical(img, vertices=True)
    if with_v and with_cripser:
        case["cripserV"] = cubicalripser(cripser, img)
    return case


cases = []
# --- Rips
a = rng.random(60) * 2 * np.pi
circle = np.stack([np.cos(a), np.sin(a)], 1) * (1 + 0.15 * (rng.random((60, 1)) - 0.5))
cases.append(rips_case("noisy circle, 60 points, enclosing radius", points=circle, maxdim=1))
cases.append(rips_case("noisy circle, 60 points, threshold 0.7, Z/3", points=circle, threshold=0.7, maxdim=1, modulus=3))
g = rng.normal(size=(40, 3))
sphere = g / np.linalg.norm(g, axis=1, keepdims=True)
cases.append(rips_case("sphere, 40 points, H2, enclosing radius", points=sphere, maxdim=2))
cases.append(rips_case("sphere, 40 points, H2, threshold 0.9", points=sphere, threshold=0.9, maxdim=2))
grid = np.array([[x, y] for y in range(6) for x in range(5)], dtype=float)
cases.append(rips_case("5x6 integer grid (ties), threshold 1.5, H2", points=grid, threshold=1.5, maxdim=2))
quant = np.floor(rng.random((50, 2)) * 6)
quant = quant + 0.0
cases.append(rips_case("50 points on a 6x6 lattice (duplicates and ties), threshold 2.5", points=quant, threshold=2.5, maxdim=1))
cube = rng.random((30, 4))
cases.append(rips_case("30 points in 4D, H3, enclosing radius", points=cube, maxdim=3))
m = rng.random((14, 14)) * 5
m = np.floor(m * 4) / 4  # ties
m = (m + m.T) / 2
np.fill_diagonal(m, 0)
cases.append(rips_case("random 14x14 distance matrix with ties, H3, Z/5", matrix=m, maxdim=3, modulus=5))
cases.append(rips_case("random 14x14 distance matrix with ties, threshold 3, H2", matrix=m, threshold=3.0, maxdim=2))
# --- Cubical
cases.append(cubical_case("random 9x7 image", rng.random((7, 9))))
cases.append(cubical_case("quantized 13x10 image (heavy ties)", np.floor(rng.random((10, 13)) * 4)))
yy, xx = np.mgrid[0:24, 0:32]
smooth = 0.02 * rng.random((24, 32))
for _ in range(6):
    cx, cy, s, amp = rng.random() * 32, rng.random() * 24, 2 + rng.random() * 5, rng.random() * 2 - 1
    smooth += amp * np.exp(-((xx - cx) ** 2 + (yy - cy) ** 2) / (2 * s * s))
cases.append(cubical_case("smooth 32x24 field", smooth))
# cripser 0.0.34 (V) returns only the essential pair on one-row images (see
# the docstring), so this case has no cripser V oracle.
cases.append(cubical_case("1x17 strip", rng.random((1, 17)), with_cripser=False))
# The observed cripser V output on a one-row image is kept as a record, not
# used as an oracle.
row = np.array([[0, 2, 1, 3, 0.5]])
row_case = cubical_case("one-row image [[0, 2, 1, 3, 0.5]]", row, with_cripser=False)
row_case["cripserV_observed"] = cubicalripser(cripser, row)
cases.append(row_case)
cases.append(cubical_case("random 5x4x3 volume", rng.random((3, 4, 5))))
cases.append(cubical_case("quantized 6x6x5 volume (ties)", np.floor(rng.random((5, 6, 6)) * 3)))

meta = {
    "generator": "scripts/generate_rust_core_fixtures.py",
    "python": sys.version.split()[0],
    "gudhi": gudhi.__version__,
    "ripser": ripser.__version__,
    "cripser": getattr(cripser, "__version__", "0.0.34"),
    "numpy": np.__version__,
}
OUT.parent.mkdir(parents=True, exist_ok=True)
OUT.write_text(json.dumps({"meta": meta, "cases": cases}, indent=None, separators=(",", ":")) + "\n")
print(f"wrote {len(cases)} cases to {OUT}")
