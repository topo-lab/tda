#!/usr/bin/env python3
"""
Harvest test cases from rhomboidtiling (k-fold cover / order-k Delaunay mosaic).
Outputs:
  test/fixtures/upstream/rhomboidtiling/
    kfold_cases.json
    MANIFEST.json
"""

import json
import math
import os
import subprocess

REPO_URL = "https://github.com/geoo89/rhomboidtiling"
cmd = ["git", "-C", "research/rust-port-2026-10/37-upstream-tests/gemini-tdalibs/clones/rhomboidtiling", "rev-parse", "HEAD"]
COMMIT = subprocess.check_output(cmd).decode().strip()
LICENSE = "MIT"

OUT_DIR = "test/fixtures/upstream/rhomboidtiling"
os.makedirs(OUT_DIR, exist_ok=True)

kfold_cases = {
    "toy_example_k1": {
        "description": "5-point toy example from tests_3d.cpp under order k=1",
        "points": [
            0.0, 0.0, 0.0,
            0.0, 4.0, 4.0,
            4.0, 4.0, 0.0,
            4.0, 0.0, 4.0,
            -10.0, 2.0, 2.0
        ],
        "k": 1,
        "expected_tetrahedra": [
            [0, 1, 2, 3],
            [0, 1, 2, 4],
            [0, 1, 3, 4]
        ],
        "expected_simplices": [
            {"vertices": [0], "filtration": 0.0},
            {"vertices": [1], "filtration": 0.0},
            {"vertices": [2], "filtration": 0.0},
            {"vertices": [3], "filtration": 0.0},
            {"vertices": [4], "filtration": 0.0},
            {"vertices": [0, 1], "filtration": 8.0},
            {"vertices": [0, 2], "filtration": 8.0},
            {"vertices": [0, 3], "filtration": 8.0},
            {"vertices": [0, 4], "filtration": 27.0},
            {"vertices": [1, 2], "filtration": 8.0},
            {"vertices": [1, 3], "filtration": 8.0},
            {"vertices": [1, 4], "filtration": 27.0},
            {"vertices": [2, 3], "filtration": 8.0},
            {"vertices": [2, 4], "filtration": 116.28},
            {"vertices": [3, 4], "filtration": 116.28},
            {"vertices": [0, 1, 2], "filtration": 32.0 / 3.0},
            {"vertices": [0, 1, 3], "filtration": 32.0 / 3.0},
            {"vertices": [0, 1, 4], "filtration": 29.16},
            {"vertices": [0, 2, 3], "filtration": 32.0 / 3.0},
            {"vertices": [0, 2, 4], "filtration": 116.28},
            {"vertices": [0, 3, 4], "filtration": 116.28},
            {"vertices": [1, 2, 3], "filtration": 32.0 / 3.0},
            {"vertices": [1, 2, 4], "filtration": 116.28},
            {"vertices": [1, 3, 4], "filtration": 116.28},
            {"vertices": [0, 1, 2, 3], "filtration": 12.0},
            {"vertices": [0, 1, 2, 4], "filtration": 116.28},
            {"vertices": [0, 1, 3, 4], "filtration": 116.28}
        ],
        "tolerance": 1e-9
    },
    "toy_example_k2": {
        "description": "5-point toy example from tests_3d.cpp under order k=2",
        "points": [
            0.0, 0.0, 0.0,
            0.0, 4.0, 4.0,
            4.0, 4.0, 0.0,
            4.0, 0.0, 4.0,
            -10.0, 2.0, 2.0
        ],
        "k": 2,
        "expected_mosaic_vertices": [
            [0, 1], [0, 2], [0, 3], [1, 2], [1, 3],
            [2, 3], [0, 4], [1, 4], [2, 4], [3, 4]
        ],
        "expected_vertex_filtrations": {
            "0,1": 8.0,
            "0,2": 8.0,
            "0,3": 8.0,
            "1,2": 8.0,
            "1,3": 8.0,
            "2,3": 8.0,
            "0,4": 27.0,
            "1,4": 27.0,
            "2,4": 116.28,
            "3,4": 116.28
        },
        "expected_edge_filtrations": {
            "0,1|0,4": 29.16,
            "0,2|0,4": 72.47368421052632
        },
        "expected_diagnostics": {
            "topRhomboids": 5,
            "octahedra": 3
        },
        "tolerance": 1e-9
    },
    "noncritical_minimal_k1": {
        "description": "4-point minimal noncritical rhomboid test from tests_3d.cpp under order k=1",
        "points": [
            0.0, 0.0, 0.0,
            0.0, -1.0, 2.0,
            0.0, 2.0, -1.0,
            1.0, 0.0, 0.0
        ],
        "k": 1,
        "expected_simplices": [
            {"vertices": [0], "filtration": 0.0},
            {"vertices": [1], "filtration": 0.0},
            {"vertices": [2], "filtration": 0.0},
            {"vertices": [3], "filtration": 0.0},
            {"vertices": [0, 3], "filtration": 0.25},
            {"vertices": [0, 1], "filtration": 1.25},
            {"vertices": [0, 2], "filtration": 1.25},
            {"vertices": [1, 3], "filtration": 1.5},
            {"vertices": [2, 3], "filtration": 1.5},
            {"vertices": [0, 1, 3], "filtration": 1.5},
            {"vertices": [0, 2, 3], "filtration": 1.5},
            {"vertices": [1, 2], "filtration": 12.5},
            {"vertices": [0, 1, 2], "filtration": 12.5},
            {"vertices": [1, 2, 3], "filtration": 12.75},
            {"vertices": [0, 1, 2, 3], "filtration": 12.75}
        ],
        "tolerance": 1e-9
    },
    "non_convex_cluster_k2": {
        "description": "6-point non-convex cluster test from tests_3d.cpp under order k=2",
        "points": [
            0.0, 0.0, 3.0,
            0.0, -1.5, -1.8,
            -0.07, 3.67, -2.03,
            -2.37, 3.08, 2.49,
            2.32, 4.37, 0.4,
            0.0, -1.5, 0.0
        ],
        "k": 2,
        "expected_top_dimension": 3
    }
}

with open(f"{OUT_DIR}/kfold_cases.json", "w") as f:
    json.dump(kfold_cases, f, indent=2)

manifest = {
    "package": "rhomboidtiling",
    "repository": REPO_URL,
    "commit": COMMIT,
    "license": LICENSE,
    "sources": [
        "src/tests_3d.cpp",
        "example_data/example_input.txt",
        "example_data/noncritical.txt"
    ],
    "cases": {
        "kfold_cases": {
            "file": "kfold_cases.json",
            "count": len(kfold_cases),
            "description": "Order-k Delaunay mosaic / k-fold cover test cases for 3D point configurations (toy example, noncritical minimal, non-convex cluster)"
        }
    },
    "tolerances": {
        "exact_simplices": "1e-9 relative tolerance (values are exact rational arithmetic in CGAL kernel, evaluated as float64)"
    },
    "out_of_scope": [
        {
            "feature": "2D order-k Delaunay mosaics (tests_2d.cpp)",
            "reason": "tda-wasm kFoldCoverComplex specifically implements the 3D k-fold cover algorithm (points.d must be 3)"
        },
        {
            "feature": "Higher order k >= n - 2 for n points",
            "reason": "3D order-k Delaunay triangulation requires n >= k + 3 points"
        }
    ]
}

with open(f"{OUT_DIR}/MANIFEST.json", "w") as f:
    json.dump(manifest, f, indent=2)

print(f"rhomboidtiling harvested successfully: {len(kfold_cases)} cases")
