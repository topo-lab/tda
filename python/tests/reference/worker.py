"""Runs in the reference interpreter (TDA_REFERENCE_PYTHON, with GUDHI,
ripser and POT): reads jobs as JSON on stdin and writes their results as
JSON on stdout. Doubles are written with repr, so they round-trip; an
infinite death is null."""

import json
import math
import sys

import gudhi
import numpy as np
import ot
import ripser
from gudhi.representations import Landscape, PersistenceImage


def bars(pairs):
    return [[int(d), float(b), None if math.isinf(e) else float(e)] for d, (b, e) in pairs]


def run(job):
    kind = job["kind"]
    if kind == "power_cell":
        alpha = gudhi.AlphaComplex(points=job["points"], weights=job["weights"], precision="exact")
        tree = alpha.create_simplex_tree()
        return list(tree.get_filtration())
    if kind == "rips_gudhi":
        st = gudhi.RipsComplex(points=job["points"]).create_simplex_tree(max_dimension=job["max_dim"] + 1)
        st.compute_persistence(homology_coeff_field=job["coeff"], min_persistence=0)
        return [b for b in bars(st.persistence()) if b[0] <= job["max_dim"]]
    if kind == "rips_ripser":
        dgms = ripser.ripser(np.asarray(job["points"]), maxdim=job["max_dim"], coeff=job["coeff"])["dgms"]
        return [[k, float(b), None if math.isinf(e) else float(e)] for k, d in enumerate(dgms) for b, e in d if e > b]
    if kind == "alpha":
        st = gudhi.AlphaComplex(points=job["points"]).create_simplex_tree()
        st.compute_persistence(min_persistence=0)
        return bars(st.persistence())
    if kind == "cubical":
        c = gudhi.CubicalComplex(top_dimensional_cells=np.asarray(job["image"]))
        c.compute_persistence(homology_coeff_field=job["coeff"], min_persistence=0)
        return bars(c.persistence())
    if kind == "distances":
        a, b = np.asarray(job["a"]).reshape(-1, 2), np.asarray(job["b"]).reshape(-1, 2)
        out = {"bottleneck": float(gudhi.bottleneck_distance(a, b, e=0))}
        from gudhi.wasserstein import wasserstein_distance

        out["wasserstein"] = [float(wasserstein_distance(a, b, order=q, internal_p=p)) for q, p in job["orders"]]
        # POT: the same assignment with the diagonal as one extra point per side.
        out["pot"] = []
        n, m = len(a), len(b)
        for q, p in job["orders"]:
            cost = np.zeros((n + 1, m + 1))
            for i in range(n):
                for j in range(m):
                    cost[i, j] = np.linalg.norm(a[i] - b[j], ord=p) ** q
            proj = lambda x: np.linalg.norm([(x[1] - x[0]) / 2, (x[1] - x[0]) / 2], ord=p) ** q
            cost[:n, m] = [proj(x) for x in a]
            cost[n, :m] = [proj(x) for x in b]
            wa = np.append(np.ones(n), m)
            wb = np.append(np.ones(m), n)
            out["pot"].append(float(ot.emd2(wa, wb, cost) ** (1 / q)))
        return out
    if kind == "representations":
        d = np.asarray(job["diagram"])
        land = Landscape(num_landscapes=4, resolution=17, sample_range=[-2, 4], keep_endpoints=True)
        landscapes = (land.fit_transform([d])[0] / math.sqrt(2)).reshape(4, 17)
        sigma, power = job["sigma"], job["power"]
        image = PersistenceImage(bandwidth=sigma, weight=lambda x: x[1] ** power, resolution=[6, 4], im_range=[-2 + 4 / 12, 2 - 4 / 12, 0.5, 3.5])
        pixels = image.fit_transform([d])[0] * (2 * math.pi * sigma**2)
        return {"landscapes": landscapes.tolist(), "image": pixels.tolist()}
    raise ValueError(kind)


json.dump([run(job) for job in json.load(sys.stdin)], sys.stdout)
