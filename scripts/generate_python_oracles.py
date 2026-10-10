#!/usr/bin/env python3
"""Regenerate independent Python comparison fixtures; never runs our implementation.

python scripts/generate_python_oracles.py [output.json]
Requires scripts/requirements-oracles.txt. Null encodes +infinity.
The committed fixtures make the Node tests independent of Python availability.
"""
import itertools
import json
import math
import re
from pathlib import Path
import sys

import gudhi
from gudhi.representations import Landscape, PersistenceImage
import numpy as np
import scipy
import kmapper
from sklearn.cluster import DBSCAN
from scipy.spatial.distance import cdist
from scipy.sparse.csgraph import connected_components
from scipy.optimize import linear_sum_assignment


def barcode(complex_, field=2):
    if isinstance(complex_, gudhi.SimplexTree):
        complex_.compute_persistence(homology_coeff_field=field, persistence_dim_max=True)
    else:
        complex_.compute_persistence(homology_coeff_field=field)
    return sorted([
        {"dimension": d, "birth": float(b), "death": None if math.isinf(e) else float(e)}
        for d in range(complex_.dimension() + 1)
        for b, e in complex_.persistence_intervals_in_dimension(d)
    ], key=lambda p: (p["dimension"], p["birth"], math.inf if p["death"] is None else p["death"]))


def simplices(tree):
    return [{"vertices": list(s), "filtration": float(f)} for s, f in tree.get_filtration()]


def enclosing_radius(points):
    # A smallest enclosing ball has <= d+1 support points. Exhaustive support
    # enumeration plus independent NumPy linear algebra, on small test clouds.
    best = math.inf
    for size in range(1, min(len(points), points.shape[1] + 1) + 1):
        for subset in itertools.combinations(points, size):
            support = np.asarray(subset)
            origin = support[0]
            differences = support[1:] - origin
            center = origin + np.linalg.lstsq(differences, (differences ** 2).sum(axis=1) / 2, rcond=None)[0] if size > 1 else origin
            radius = np.linalg.norm(center - origin)
            if np.all(np.linalg.norm(points - center, axis=1) <= radius + 1e-10):
                best = min(best, float(radius))
    assert math.isfinite(best)
    return best


def diagram_wasserstein(a, b, q):
    """Independent diagonal-augmented assignment with an L-infinity ground cost."""
    aa = np.asarray([[p["birth"], p["death"]] for p in a if p["death"] is not None]).reshape(-1, 2)
    bb = np.asarray([[p["birth"], p["death"]] for p in b if p["death"] is not None]).reshape(-1, 2)
    ea = sorted(p["birth"] for p in a if p["death"] is None)
    eb = sorted(p["birth"] for p in b if p["death"] is None)
    if len(ea) != len(eb):
        return None
    n, m = len(aa), len(bb)
    costs = np.full((n + m, n + m), np.inf)
    costs[:n, :m] = cdist(aa, bb, metric="chebyshev") ** q
    costs[np.arange(n), m + np.arange(n)] = ((aa[:, 1] - aa[:, 0]) / 2) ** q
    costs[n + np.arange(m), np.arange(m)] = ((bb[:, 1] - bb[:, 0]) / 2) ** q
    costs[n:, m:] = 0
    rows, cols = linear_sum_assignment(costs)
    total = costs[rows, cols].sum() + sum(abs(x-y) ** q for x,y in zip(ea, eb))
    return float(total ** (1/q))


def generate():
    rng = np.random.default_rng(20261004)
    data = {"metadata": {"gudhi": gudhi.__version__, "numpy": np.__version__, "scipy": scipy.__version__, "seed": 20261004,
        "conventions": "Cubical dimensions[0] varies fastest. Alpha is squared radius; Cech is radius. Landscape is divided by sqrt(2); image adapts normalized Gaussian to unnormalized pixel-center samples."},
        "rips": [], "alpha": [], "cubical_top": [], "cubical_vertex": [], "cech": [], "witness": [], "representations": [], "mapper_components": [], "mapper": [], "distances": []}
    data["metadata"]["kmapper"] = kmapper.__version__
    for trial in range(24):
        n, d = 4 + trial % 5, 1 + trial % 4
        pts = rng.integers(-2, 3, (n, d)).astype(float) if trial % 2 else rng.normal(size=(n, d))
        if trial % 5 == 0:
            pts[-1] = pts[0]
        matrix = cdist(pts, pts)
        # Fixed thresholds keep backend rounding at sqrt comparisons out of
        # these random cases; exact-threshold contracts have separate tests.
        threshold, field = 1.5 + trial % 3, [2, 3, 11][trial % 3]
        tree = gudhi.RipsComplex(distance_matrix=matrix, max_edge_length=threshold).create_simplex_tree(max_dimension=3)
        pairs = barcode(tree, field)
        levels = sorted(set([0, threshold] + [float(f) for _, f in tree.get_filtration()]))
        data["rips"].append({"points": pts.ravel().tolist(), "dimension": d, "matrix": matrix.ravel().tolist(), "threshold": threshold, "field": field, "simplices": simplices(tree), "pairs": pairs,
            "levels": levels, "betti": [tree.persistent_betti_numbers(t, t) for t in levels],
            "persistent_betti": tree.persistent_betti_numbers(0, threshold)})
    for trial in range(12):
        pts = rng.normal(size=(8, 3))
        # Our alpha API explicitly supports nonnegative weights only.
        weights = np.zeros(8) if trial % 2 == 0 else rng.uniform(0, 0.3, 8)
        tree = gudhi.AlphaComplex(points=pts, weights=weights, precision="safe").create_simplex_tree()
        data["alpha"].append({"points": pts.tolist(), "weights": weights.tolist(), "simplices": simplices(tree), "pairs": barcode(tree)})
    for trial in range(48):
        dims = [2 + trial % 4, 2 + (trial // 4) % 3]
        if trial % 3 == 0:
            dims.append(2)
        field = [2, 3, 11][trial % 3]
        values = rng.integers(-3, 5, math.prod(dims)).astype(float)
        cub = gudhi.CubicalComplex(dimensions=dims, top_dimensional_cells=values)
        data["cubical_top"].append({"dimensions": dims, "data": values.tolist(), "field": field, "pairs": barcode(cub, field),
            "cells": cub.all_cells().ravel(order="F").tolist()})
    for trial in range(120):
        width, height = 1 + trial % 9, 1 + (trial // 9) % 8
        values = rng.integers(-3, 5, width * height).astype(float) if trial % 2 else rng.normal(size=width * height)
        cub = gudhi.CubicalComplex(dimensions=[width, height], vertices=values)
        data["cubical_vertex"].append({"width": width, "height": height, "data": values.tolist(), "pairs": barcode(cub)})
    for trial in range(12):
        pts = rng.normal(size=(5, 2 + trial % 2))
        tree = gudhi.SimplexTree()
        for size in range(1, 4):
            for subset in itertools.combinations(range(len(pts)), size):
                tree.insert(subset, enclosing_radius(pts[list(subset)]))
        data["cech"].append({"points": pts.ravel().tolist(), "dimension": pts.shape[1], "simplices": simplices(tree), "pairs": barcode(tree)})
    for trial in range(12):
        pts = rng.normal(size=(10, 2 + trial % 2))
        count = 3 + trial % 4
        selected = [0]
        distances = np.sum((pts - pts[0]) ** 2, axis=1)
        while len(selected) < count:
            next_ = int(np.argmax(distances))
            selected.append(next_)
            distances = np.minimum(distances, np.sum((pts - pts[next_]) ** 2, axis=1))
        tree = gudhi.EuclideanWitnessComplex(landmarks=pts[selected], witnesses=pts).create_simplex_tree(max_alpha_square=0.8, limit_dimension=2)
        data["witness"].append({"points": pts.ravel().tolist(), "dimension": pts.shape[1], "landmarks": count, "simplices": simplices(tree), "pairs": barcode(tree)})
    for trial in range(12):
        diagram = np.column_stack((rng.uniform(-1, 1, 5), rng.uniform(1.1, 3, 5)))
        # GUDHI Landscape uses sqrt(2) normalization and endpoint sampling.
        land = Landscape(num_landscapes=4, resolution=17, sample_range=[-2, 4], keep_endpoints=True)
        landscapes = (land.fit_transform([diagram])[0] / math.sqrt(2)).reshape(4, 17)
        sigma, power = 0.3, 1 + trial % 2
        bounds = {"birthMin": -2, "birthMax": 2, "persMin": 0, "persMax": 4}
        # GUDHI samples endpoints and normalizes Gaussian densities; move its
        # endpoints to our first/last pixel centers and undo normalization.
        image = PersistenceImage(bandwidth=sigma, weight=lambda p: p[1] ** power, resolution=[6, 4], im_range=[-2 + 4/12, 2 - 4/12, 0.5, 3.5])
        pixels = image.fit_transform([diagram])[0] * (2 * math.pi * sigma ** 2)
        data["representations"].append({"diagram": diagram.tolist(), "evaluation": np.linspace(-2, 4, 17).tolist(), "landscapes": landscapes.tolist(), "sigma": sigma, "power": power, "bounds": bounds, "image": pixels.tolist()})
    for trial in range(24):
        pts = rng.integers(-2, 3, (8, 2 + trial % 2)).astype(float)
        epsilon = [0.1, 1, 2, 3][trial % 4]
        members = list(range(8)) if trial % 2 else [0, 2, 3, 5, 7]
        _, labels = connected_components(cdist(pts[members], pts[members]) <= epsilon, directed=False)
        clusters = [[members[i] for i in range(len(members)) if labels[i] == label] for label in sorted(set(labels))]
        data["mapper_components"].append({"points": pts.ravel().tolist(), "dimension": pts.shape[1], "epsilon": epsilon, "members": members, "clusters": clusters})
    for trial in range(12):
        pts = rng.normal(size=(12, 2))
        intervals, overlap, epsilon = 3 + trial % 3, [0, 0.25, 0.5][trial % 3], 0.7
        lens = pts[:, 0]
        lo, hi = float(lens.min()), float(lens.max())
        length = (hi - lo) / (intervals - (intervals - 1) * overlap)
        step = length * (1 - overlap)
        bounds = [[lo + j * step, hi if j == intervals - 1 else lo + (j+1) * step + overlap * length] for j in range(intervals)]
        # KeplerMapper's default cover expands beyond the lens range; supply
        # the same explicit closed intervals. Keep empty cubes to preserve IDs.
        class ExplicitCover:
            n_cubes, perc_overlap = intervals, overlap
            def fit(self, _):
                return bounds
            def transform(self, indexed_lens):
                return [indexed_lens[(indexed_lens[:, 1] >= a) & (indexed_lens[:, 1] <= b)] for a,b in bounds]
        graph = kmapper.KeplerMapper(verbose=0).map(lens[:,None], X=pts, cover=ExplicitCover(), clusterer=DBSCAN(eps=epsilon, min_samples=1), remove_duplicate_nodes=False)
        keys = sorted(graph["nodes"], key=lambda key: tuple(map(int, re.findall(r"\d+",key))))
        nodes = [{"id":i,"coverSet":int(key.split("_")[0][4:]),"members":sorted(graph["nodes"][key]),"size":len(graph["nodes"][key])} for i,key in enumerate(keys)]
        edges = []
        for a,b in itertools.combinations(range(len(keys)),2):
            if keys[b] in graph["links"].get(keys[a],[]) or keys[a] in graph["links"].get(keys[b],[]):
                edges.append({"source":a,"target":b,"weight":len(set(nodes[a]["members"]) & set(nodes[b]["members"]))})
        data["mapper"].append({"points":pts.ravel().tolist(),"intervals":intervals,"overlap":overlap,"epsilon":epsilon,"lens":lens.tolist(),"bounds":bounds,"nodes":nodes,"edges":edges})
    for trial in range(24):
        def make_diagram(n):
            result = []
            for j in range(n):
                birth = float(rng.uniform(-1, 2))
                result.append({"dimension": j % 2, "birth": birth, "death": birth + float(rng.uniform(0.1, 4))})
            if trial % 3 == 0:
                result.append({"dimension": 0, "birth": float(rng.uniform(-1, 1)), "death": None})
            return result
        a, b = make_diagram(trial % 6), make_diagram((trial + 3) % 6)
        expected = []
        for dimension in [None, 0, 1, 2]:
            aa = a if dimension is None else [p for p in a if p["dimension"] == dimension]
            bb = b if dimension is None else [p for p in b if p["dimension"] == dimension]
            xy = lambda diag: np.asarray([[p["birth"], math.inf if p["death"] is None else p["death"]] for p in diag]).reshape(-1, 2)
            bottleneck = float(gudhi.bottleneck_distance(xy(aa), xy(bb), e=0))
            expected.append({"dimension": dimension, "bottleneck": bottleneck if math.isfinite(bottleneck) else None, "wasserstein": [diagram_wasserstein(aa, bb, q) for q in [1, 2, 3]]})
        data["distances"].append({"a": a, "b": b, "expected": expected})
    return data


if __name__ == "__main__":
    destination = Path(sys.argv[1]) if len(sys.argv) > 1 else Path(__file__).resolve().parents[1] / "test/fixtures/python_oracles.json"
    destination.write_text(json.dumps(generate(), separators=(",", ":"), allow_nan=False) + "\n")
    print(destination)
