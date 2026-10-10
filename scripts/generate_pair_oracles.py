#!/usr/bin/env python3
"""Exact GUDHI simplex pair identities, including ties and implicit faces.

Regeneration is deterministic. --output permits live checks without changing
the committed fixture. Python and C++ use GUDHI Simplex_tree tie ordering;
pair identities are not claimed canonical across other reduction orderings.
"""
import argparse
import itertools
import json
from pathlib import Path

import gudhi
import numpy as np


def generate():
    rng = np.random.default_rng(20261004)
    cases = []
    inputs = [
        [],
        [{"vertices": [2], "filtration": 0}, {"vertices": [1], "filtration": 0},
         {"vertices": [0], "filtration": 0}, {"vertices": [0, 1], "filtration": 1},
         {"vertices": [1, 2], "filtration": 1}, {"vertices": [0, 2], "filtration": 2}],
        [{"vertices": [0, 1, 2], "filtration": 3},
         {"vertices": [0, 2], "filtration": 2}],
        [{"vertices": [0], "filtration": 0}, {"vertices": [1], "filtration": 5e-11},
         {"vertices": [0, 1], "filtration": 1}],
    ]
    for trial in range(20):
        n = 4 + trial % 4
        vertices = rng.integers(-3, 2, n)
        edges = {}
        data = [{"vertices": [i], "filtration": int(vertices[i])} for i in range(n)]
        for i, j in itertools.combinations(range(n), 2):
            if rng.random() < .75:
                value = max(int(vertices[i]), int(vertices[j])) + int(rng.integers(0, 4))
                edges[i, j] = value
                data.append({"vertices": [i, j], "filtration": value})
        for triple in itertools.combinations(range(n), 3):
            faces = list(itertools.combinations(triple, 2))
            if all(face in edges for face in faces) and rng.random() < .7:
                value = max(edges[face] for face in faces) + int(rng.integers(0, 3))
                data.append({"vertices": list(triple), "filtration": value})
        rng.shuffle(data)
        inputs.append(data)
    for index, data in enumerate(inputs):
        for field in [2, 3, 11]:
            tree = gudhi.SimplexTree()
            for simplex in data:
                tree.insert(simplex["vertices"], simplex["filtration"])
            tree.persistence(homology_coeff_field=field, persistence_dim_max=True)
            pairs = []
            for birth, death in tree.persistence_pairs():
                pairs.append({"dimension": len(birth)-1,
                    "birth_simplex": sorted(birth), "death_simplex": sorted(death),
                    "birth_time": tree.filtration(birth),
                    "death_time": tree.filtration(death) if death else None})
            pairs.sort(key=lambda p: (p["dimension"], p["birth_simplex"], p["death_simplex"]))
            cases.append({"name": f"case-{index}-F{field}", "field": field,
                          "simplices": data, "pairs": pairs})
    return {"oracle": "GUDHI SimplexTree.persistence_pairs", "gudhi": gudhi.__version__,
            "numpy": np.__version__, "seed": 20261004, "cases": cases}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, default=Path(__file__).resolve().parents[1] / "test/fixtures/python_pairs.json")
    args = parser.parse_args()
    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.write_text(json.dumps(generate(), separators=(",", ":"), allow_nan=False) + "\n")
    print(args.output)
