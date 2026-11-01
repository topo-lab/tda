"""Representative cocycles from ripser.py, for test/rips_representatives.test.mjs.

    python test/fixtures/rips_representatives/ripser_py.py   # writes ripser_py.json

Each case runs `ripser(D, maxdim, coeff, distance_matrix=True,
do_cocycles=True)` (no threshold: ripser.py cuts at the enclosing radius) on
the Euclidean distance matrix computed the way topolab TDA computes it (sum of
squared coordinate differences in coordinate order, then sqrt, in double), so
both sides see the same edge lengths; ripser.py rounds them to float32.

Recorded per case: the diagram (float32 values, as Python floats) and, per
dimension >= 1, one cocycle per bar in ripser.py's order, each a list of
[v_0, ..., v_k, c] rows with c in [0, coeff) (ripser.py's own normalization).
The test checks these cocycles with the same checker as topolab TDA's (on the
float32 filtration) and compares them with topolab TDA's cocycles.
"""
import json
import math
import os

import numpy as np
import ripser

HERE = os.path.dirname(os.path.abspath(__file__))
DATASETS = os.path.join(HERE, "..", "datasets")


def dataset(name, first=None):
    with open(os.path.join(DATASETS, name + ".json")) as f:
        raw = json.load(f)
    dim = raw.get("dimension", 2)
    pts = raw["points"]
    if first:
        pts = pts[: first * dim]
    return pts, dim


def distance_matrix(points, dim):
    n = len(points) // dim
    d = np.zeros((n, n))
    for i in range(n):
        for j in range(i + 1, n):
            s = 0.0
            for k in range(dim):
                diff = points[i * dim + k] - points[j * dim + k]
                s += diff * diff
            d[i, j] = d[j, i] = math.sqrt(s)
    return d


def lattice(k, dim):
    out = []
    for i in range(k ** dim):
        r = i
        for _ in range(dim):
            out.append(float(r % k))
            r //= k
    return out


def run(case_id, source, points, dim, maxdim, coeff):
    D = distance_matrix(points, dim)
    res = ripser.ripser(D, maxdim=maxdim, coeff=coeff, distance_matrix=True, do_cocycles=True)
    dgms = [[[float(b), None if math.isinf(d) else float(d)] for b, d in dgm] for dgm in res["dgms"]]
    cocycles = [[c.tolist() for c in per_dim] for per_dim in res["cocycles"]]
    return {"id": case_id, "source": source, "maxdim": maxdim, "coeff": coeff, "dgms": dgms, "cocycles": cocycles}


def main():
    cases = []
    circle, d2 = dataset("noisy_circle_2d")
    cases.append(run("noisy_circle_2d/p2", {"dataset": "noisy_circle_2d"}, circle, d2, 1, 2))
    cases.append(run("noisy_circle_2d/p3", {"dataset": "noisy_circle_2d"}, circle, d2, 1, 3))
    dogbone, _ = dataset("dogbone_2d")
    cases.append(run("dogbone_2d/p2", {"dataset": "dogbone_2d"}, dogbone, 2, 1, 2))
    ellipse, _ = dataset("ellipse_2d")
    cases.append(run("ellipse_2d/p5", {"dataset": "ellipse_2d"}, ellipse, 2, 1, 5))
    sphere50, d3 = dataset("sphere_3d", 50)
    cases.append(run("sphere_3d_first50/p2", {"dataset": "sphere_3d", "first": 50}, sphere50, d3, 2, 2))
    cases.append(run("sphere_3d_first50/p3", {"dataset": "sphere_3d", "first": 50}, sphere50, d3, 2, 3))
    sphere, _ = dataset("sphere_3d")
    cases.append(run("sphere_3d/p2", {"dataset": "sphere_3d"}, sphere, d3, 2, 2))
    rings, _ = dataset("dense_ring_sparse_ring_3d")
    cases.append(run("dense_ring_sparse_ring_3d/p2", {"dataset": "dense_ring_sparse_ring_3d"}, rings, 3, 1, 2))
    grid = lattice(4, 2)
    cases.append(run("grid_4x4/p2", {"points": grid, "dim": 2}, grid, 2, 1, 2))
    rng = np.random.default_rng(20261005)
    cloud = [float(x) for x in rng.random(30 * 3)]
    cases.append(run("cloud30_3d/p7", {"points": cloud, "dim": 3}, cloud, 3, 2, 7))
    out = {
        "generator": "test/fixtures/rips_representatives/ripser_py.py",
        "ripser": ripser.__version__,
        "numpy": np.__version__,
        "cases": cases,
    }
    with open(os.path.join(HERE, "ripser_py.json"), "w") as f:
        json.dump(out, f, separators=(",", ":"))
        f.write("\n")


if __name__ == "__main__":
    main()
