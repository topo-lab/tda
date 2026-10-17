import os
import json
import numpy as np
from ripser import ripser
import itertools

UPSTREAM_DIR = "test/fixtures/upstream/ripser"
os.makedirs(UPSTREAM_DIR, exist_ok=True)

manifest = {
    "package": "ripser",
    "sources": [
        {
            "name": "Ripser",
            "url": "https://github.com/Ripser/ripser",
            "commit": "01add51ff64aaf40889483260cc5c3b7d0f2a1e7",
            "licence": "MIT"
        },
        {
            "name": "ripser.py",
            "url": "https://github.com/scikit-tda/ripser.py",
            "commit": "505fa1c1817ea2a40909550a43e88dddd511ebb6",
            "licence": "MIT"
        }
    ],
    "cases": [],
    "out_of_scope": [
        {
            "name": "test_full_nonzerobirths",
            "source_file": "tests/test_ripser.py",
            "source_test": "TestParams.test_full_nonzerobirths",
            "reason": "Non-zero diagonal entries in distance matrix represent lower-star filtration on vertices, outside the standard metric distance matrix Rips complex API."
        },
        {
            "name": "test_greedyperm",
            "source_file": "tests/test_ripser.py",
            "source_test": "TestParams.test_greedyperm_circlebottleneck",
            "reason": "Greedy permutation subsampling (n_perm) is a wrapper-level preprocessing heuristic not in our public API."
        },
        {
            "name": "test_correlation_to_distance",
            "source_file": "tests/test_ripser.py",
            "source_test": "TestCorrelationToDistance",
            "reason": "Correlation-to-distance matrix conversion is a data preprocessing utility, not a persistent homology algorithm."
        }
    ]
}

import math

def parse_lower_dm(path):
    with open(path) as f:
        text = f.read()
    vals = [float(x.strip()) for x in text.replace('\n', ',').split(',') if x.strip()]
    L = len(vals)
    n = int((1 + math.isqrt(1 + 8 * L)) // 2)
    assert n * (n - 1) // 2 == L, f"L={L}, n={n}"
    mat = np.zeros((n, n), dtype=np.float64)
    idx = 0
    for i in range(1, n):
        for j in range(i):
            mat[i, j] = vals[idx]
            mat[j, i] = vals[idx]
            idx += 1
    return mat

def convert_diagrams(dgms):
    out = []
    for d, dgm in enumerate(dgms):
        pairs = []
        for b, death in dgm:
            pairs.append([float(b), float(death) if not np.isinf(death) else "Infinity"])
        out.append(pairs)
    return out

# 1. projective_plane Z/2
m_proj = parse_lower_dm("research/rust-port-2026-10/37-upstream-tests/gemini-tdalibs/clones/ripser/examples/projective_plane.lower_distance_matrix")
res_proj_z2 = ripser(m_proj, distance_matrix=True, maxdim=2, coeff=2)
case_proj_z2 = {
    "name": "projective_plane_z2",
    "source_url": "https://github.com/Ripser/ripser",
    "version": "01add51ff64aaf40889483260cc5c3b7d0f2a1e7",
    "file_path": "examples/projective_plane.lower_distance_matrix",
    "licence": "MIT",
    "obtained_how": "Run ripser(distance_matrix=True, maxdim=2, coeff=2)",
    "tolerance": "exact",
    "tolerance_reason": "Integer pairwise distances produce exact rational/integer birth and death values",
    "input": {
        "type": "distance_matrix",
        "n": int(m_proj.shape[0]),
        "matrix": m_proj.tolist(),
        "maxDim": 2,
        "coeff": 2
    },
    "expected": {
        "diagrams": convert_diagrams(res_proj_z2["dgms"])
    }
}
with open(os.path.join(UPSTREAM_DIR, "projective_plane_z2.json"), "w") as f:
    json.dump(case_proj_z2, f, indent=2)
manifest["cases"].append(case_proj_z2["name"])

# 2. projective_plane Z/3
res_proj_z3 = ripser(m_proj, distance_matrix=True, maxdim=2, coeff=3)
case_proj_z3 = {
    "name": "projective_plane_z3",
    "source_url": "https://github.com/Ripser/ripser",
    "version": "01add51ff64aaf40889483260cc5c3b7d0f2a1e7",
    "file_path": "examples/projective_plane.lower_distance_matrix",
    "licence": "MIT",
    "obtained_how": "Run ripser(distance_matrix=True, maxdim=2, coeff=3)",
    "tolerance": "exact",
    "tolerance_reason": "Integer distances over Z/3 yield exact empty H1 and H2",
    "input": {
        "type": "distance_matrix",
        "n": int(m_proj.shape[0]),
        "matrix": m_proj.tolist(),
        "maxDim": 2,
        "coeff": 3
    },
    "expected": {
        "diagrams": convert_diagrams(res_proj_z3["dgms"])
    }
}
with open(os.path.join(UPSTREAM_DIR, "projective_plane_z3.json"), "w") as f:
    json.dump(case_proj_z3, f, indent=2)
manifest["cases"].append(case_proj_z3["name"])

# 3. random16
m_r16 = parse_lower_dm("research/rust-port-2026-10/37-upstream-tests/gemini-tdalibs/clones/ripser/examples/random16.lower_distance_matrix")
res_r16 = ripser(m_r16, distance_matrix=True, maxdim=2)
case_r16 = {
    "name": "random16",
    "source_url": "https://github.com/Ripser/ripser",
    "version": "01add51ff64aaf40889483260cc5c3b7d0f2a1e7",
    "file_path": "examples/random16.lower_distance_matrix",
    "licence": "MIT",
    "obtained_how": "Run ripser(distance_matrix=True, maxdim=2)",
    "tolerance": "exact",
    "tolerance_reason": "Integer distances produce integer filtration values",
    "input": {
        "type": "distance_matrix",
        "n": int(m_r16.shape[0]),
        "matrix": m_r16.tolist(),
        "maxDim": 2,
        "coeff": 2
    },
    "expected": {
        "diagrams": convert_diagrams(res_r16["dgms"])
    }
}
with open(os.path.join(UPSTREAM_DIR, "random16.json"), "w") as f:
    json.dump(case_r16, f, indent=2)
manifest["cases"].append(case_r16["name"])

# 4. random20
m_r20 = parse_lower_dm("research/rust-port-2026-10/37-upstream-tests/gemini-tdalibs/clones/ripser/examples/random20.lower_distance_matrix")
res_r20 = ripser(m_r20, distance_matrix=True, maxdim=2)
case_r20 = {
    "name": "random20",
    "source_url": "https://github.com/Ripser/ripser",
    "version": "01add51ff64aaf40889483260cc5c3b7d0f2a1e7",
    "file_path": "examples/random20.lower_distance_matrix",
    "licence": "MIT",
    "obtained_how": "Run ripser(distance_matrix=True, maxdim=2)",
    "tolerance": "exact",
    "tolerance_reason": "Integer distances produce integer filtration values",
    "input": {
        "type": "distance_matrix",
        "n": int(m_r20.shape[0]),
        "matrix": m_r20.tolist(),
        "maxDim": 2,
        "coeff": 2
    },
    "expected": {
        "diagrams": convert_diagrams(res_r20["dgms"])
    }
}
with open(os.path.join(UPSTREAM_DIR, "random20.json"), "w") as f:
    json.dump(case_r20, f, indent=2)
manifest["cases"].append(case_r20["name"])

# 5. test_sparse_format from test_ripser.py
data_sparse = np.array([6.0, 8.0, 2.0, 4.0, 5.0, 9.0, 10.0, 3.0, 1.0, 1.0])
row_sparse = np.array([0, 0, 0, 0, 1, 1, 1, 2, 2, 3])
col_sparse = np.array([4, 1, 3, 2, 4, 3, 2, 3, 4, 4])
m_sparse = np.zeros((5, 5))
for v, r, c in zip(data_sparse, row_sparse, col_sparse):
    m_sparse[r, c] = v
    m_sparse[c, r] = v
res_sparse = ripser(m_sparse, distance_matrix=True, maxdim=1)
case_sparse = {
    "name": "test_sparse_format",
    "source_url": "https://github.com/scikit-tda/ripser.py",
    "version": "505fa1c1817ea2a40909550a43e88dddd511ebb6",
    "file_path": "tests/test_ripser.py",
    "test_name": "TestParams.test_sparse_format",
    "licence": "MIT",
    "obtained_how": "Asserted in ripser.py tests and run through ripser(distance_matrix=True)",
    "tolerance": "exact",
    "tolerance_reason": "Small integer distance matrix has exact integer diagram pairs",
    "input": {
        "type": "distance_matrix",
        "n": 5,
        "matrix": m_sparse.tolist(),
        "maxDim": 1,
        "coeff": 2
    },
    "expected": {
        "diagrams": convert_diagrams(res_sparse["dgms"])
    }
}
with open(os.path.join(UPSTREAM_DIR, "test_sparse_format.json"), "w") as f:
    json.dump(case_sparse, f, indent=2)
manifest["cases"].append(case_sparse["name"])

# 6. test_sphere_sparse_H2 from test_ripser.py
n_dim = 3
segment = [np.linspace(0, 1, 5)]
endpoints = [np.linspace(0, 1, 2)]
face = segment * (n_dim - 1) + endpoints
vertices = []
for k in range(n_dim):
    vertices.extend(itertools.product(*(face[k:] + face[:k])))
coords_sphere = np.unique(np.array(vertices), axis=0) # 26 unique vertices on cube surface
from sklearn.metrics.pairwise import pairwise_distances
D_sphere = pairwise_distances(coords_sphere, metric="euclidean")
thresh_sphere = 1.5
res_sphere = ripser(D_sphere, distance_matrix=True, maxdim=2, thresh=thresh_sphere)
case_sphere_h2 = {
    "name": "test_sphere_sparse_H2",
    "source_url": "https://github.com/scikit-tda/ripser.py",
    "version": "505fa1c1817ea2a40909550a43e88dddd511ebb6",
    "file_path": "tests/test_ripser.py",
    "test_name": "TestParams.test_sphere_sparse_H2",
    "licence": "MIT",
    "obtained_how": "Asserted in test: exactly 1 H2 persistence pair [1.0, 1.0] (or 1.0 birth/death depending on threshold)",
    "tolerance": "1e-6",
    "tolerance_reason": "Upstream Ripser uses 32-bit float (value_t); difference with 64-bit double precision is bounded by 1e-6 (matches exactly under Math.fround)",
    "input": {
        "type": "point_cloud",
        "d": 3,
        "coords": coords_sphere.tolist(),
        "maxDim": 2,
        "maxEdgeLength": thresh_sphere,
        "coeff": 2
    },
    "expected": {
        "diagrams": convert_diagrams(res_sphere["dgms"])
    }
}
with open(os.path.join(UPSTREAM_DIR, "test_sphere_sparse_H2.json"), "w") as f:
    json.dump(case_sphere_h2, f, indent=2)
manifest["cases"].append(case_sphere_h2["name"])

# 7. test_circle_40 from test_ripser.py (test_greedyperm_circlebottleneck)
N = 40
np.random.seed(N)
t = 2 * np.pi * np.random.rand(N)
X_circle = np.array([np.cos(t), np.sin(t)]).T
res_circle = ripser(X_circle, maxdim=1)
case_circle_40 = {
    "name": "test_circle_40",
    "source_url": "https://github.com/scikit-tda/ripser.py",
    "version": "505fa1c1817ea2a40909550a43e88dddd511ebb6",
    "file_path": "tests/test_ripser.py",
    "test_name": "TestParams.test_greedyperm_circlebottleneck",
    "licence": "MIT",
    "obtained_how": "Run ripser on 40 circle points generated with seed 40",
    "tolerance": "1e-6",
    "tolerance_reason": "Upstream Ripser uses 32-bit float (value_t); difference with 64-bit double precision is bounded by 1e-6 (matches exactly under Math.fround)",
    "input": {
        "type": "point_cloud",
        "d": 2,
        "coords": X_circle.tolist(),
        "maxDim": 1,
        "coeff": 2
    },
    "expected": {
        "diagrams": convert_diagrams(res_circle["dgms"])
    }
}
with open(os.path.join(UPSTREAM_DIR, "test_circle_40.json"), "w") as f:
    json.dump(case_circle_40, f, indent=2)
manifest["cases"].append(case_circle_40["name"])

# 8. test_random_100_seed3100
np.random.seed(3100)
X_rnd = np.random.random((100, 3))
res_rnd = ripser(X_rnd, maxdim=1)
case_rnd = {
    "name": "test_random_100_seed3100",
    "source_url": "https://github.com/scikit-tda/ripser.py",
    "version": "505fa1c1817ea2a40909550a43e88dddd511ebb6",
    "file_path": "tests/test_ripser.py",
    "test_name": "TestParams.test_maxdim",
    "licence": "MIT",
    "obtained_how": "Run ripser on 100 uniform random 3D points with seed 3100",
    "tolerance": "1e-6",
    "tolerance_reason": "Upstream Ripser uses 32-bit float (value_t); difference with 64-bit double precision is bounded by 1e-6 (matches exactly under Math.fround)",
    "input": {
        "type": "point_cloud",
        "d": 3,
        "coords": X_rnd.tolist(),
        "maxDim": 1,
        "coeff": 2
    },
    "expected": {
        "diagrams": convert_diagrams(res_rnd["dgms"])
    }
}
with open(os.path.join(UPSTREAM_DIR, "test_random_100_seed3100.json"), "w") as f:
    json.dump(case_rnd, f, indent=2)
manifest["cases"].append(case_rnd["name"])

with open(os.path.join(UPSTREAM_DIR, "MANIFEST.json"), "w") as f:
    json.dump(manifest, f, indent=2)

print(f"Generated {len(manifest['cases'])} cases for ripser.")
