#!/usr/bin/env python3
"""
Harvest test cases from HomCloud (volume-optimal cycles and optimal 1-cycles).
Outputs:
  test/fixtures/upstream/homcloud/
    optimal_volume_cases.json
    MANIFEST.json
"""

import json
import os
import subprocess

REPO_URL = "https://github.com/homcloud/homcloud"
cmd = ["git", "-C", "research/rust-port-2026-10/37-upstream-tests/gemini-tdalibs/clones/homcloud", "rev-parse", "HEAD"]
COMMIT = subprocess.check_output(cmd).decode().strip()
LICENSE = "GPL-3.0-or-later"

OUT_DIR = "test/fixtures/upstream/homcloud"
os.makedirs(OUT_DIR, exist_ok=True)

optimal_volume_cases = {
    "tetragon_map1": {
        "description": "Tetragon 1 simplicial complex from tests/test_optvol.py (MAP1)",
        "vertices": [
            0, 1, 2, 3,
            0, 1,  1, 2,  2, 3,  0, 3,  1, 3,
            0, 1, 3,  1, 2, 3
        ],
        "offsets": [
            0, 1, 2, 3, 4,
            6, 8, 10, 12, 14,
            17, 20
        ],
        "filtrations": [
            0.0, 0.0, 0.0, 0.0,
            0.0, 0.0, 0.0, 1.0, 2.0,
            3.0, 4.0
        ],
        "dim": 1,
        "expected_cycles": [
            {
                "birth": 1.0,
                "death": 4.0,
                "cycleVertices": [0, 1, 2, 3],
                "cycleSimplices": [[0, 1], [0, 3], [1, 2], [2, 3]],
                "volumeSimplices": [[1, 2, 3], [0, 1, 3]],
                "found": True
            },
            {
                "birth": 2.0,
                "death": 3.0,
                "cycleVertices": [0, 1, 3],
                "cycleSimplices": [[0, 1], [0, 3], [1, 3]],
                "volumeSimplices": [[0, 1, 3]],
                "found": True
            }
        ]
    },
    "tetragon_map2": {
        "description": "Tetragon 2 simplicial complex from tests/test_optvol.py (MAP2)",
        "vertices": [
            0, 1, 2, 3,
            0, 1,  1, 2,  2, 3,  1, 3,
            1, 2, 3,
            0, 3,
            0, 1, 3
        ],
        "offsets": [
            0, 1, 2, 3, 4,
            6, 8, 10, 12,
            15,
            17,
            20
        ],
        "filtrations": [
            0.0, 0.0, 0.0, 0.0,
            0.0, 0.0, 0.0, 1.0,
            2.0,
            3.0,
            4.0
        ],
        "dim": 1,
        "expected_cycles": [
            {
                "birth": 1.0,
                "death": 2.0,
                "cycleVertices": [1, 2, 3],
                "cycleSimplices": [[1, 2], [1, 3], [2, 3]],
                "volumeSimplices": [[1, 2, 3]],
                "found": True
            },
            {
                "birth": 3.0,
                "death": 4.0,
                "cycleVertices": [0, 1, 3],
                "cycleSimplices": [[0, 1], [0, 3], [1, 3]],
                "volumeSimplices": [[0, 1, 3]],
                "found": True
            }
        ]
    },
    "tetrahedron_boundary": {
        "description": "Simplicial 2-sphere boundary of tetrahedron from tests/test_optimal_one_cycle.py",
        "vertices": [
            0, 1, 2, 3,
            0, 1,  1, 3,  0, 3,  2, 3,  1, 2,  0, 2,
            0, 1, 3,  1, 2, 3,  0, 1, 2,  0, 2, 3
        ],
        "offsets": [
            0, 1, 2, 3, 4,
            6, 8, 10, 12, 14, 16,
            19, 22, 25, 28
        ],
        "filtrations": [
            0.0, 0.0, 0.0, 0.0,
            1.0, 2.0, 3.0, 4.0, 5.0, 6.0,
            7.0, 8.0, 9.0, 10.0
        ],
        "dim": 1,
        "query_pair": [3.0, 7.0],
        "expected_cycle": {
            "birth": 3.0,
            "death": 7.0,
            "cycleVertices": [0, 1, 3],
            "cycleSimplices": [[0, 1], [0, 3], [1, 3]],
            "volumeSimplices": [[0, 1, 3]],
            "found": True
        }
    }
}

with open(f"{OUT_DIR}/optimal_volume_cases.json", "w") as f:
    json.dump(optimal_volume_cases, f, indent=2)

manifest = {
    "package": "homcloud",
    "repository": REPO_URL,
    "commit": COMMIT,
    "license": LICENSE,
    "sources": [
        "tests/test_optvol.py",
        "tests/test_optimal_one_cycle.py",
        "homcloud/optvol.py"
    ],
    "cases": {
        "optimal_volume_cases": {
            "file": "optimal_volume_cases.json",
            "count": len(optimal_volume_cases),
            "description": "Volume-optimal cycles on simplicial test complexes (MAP1, MAP2, tetrahedron boundary)"
        }
    },
    "tolerances": {
        "exact_simplices": "Exact equality on simplex vertices and cycle/volume simplex sets"
    },
    "out_of_scope": [
        {
            "feature": "Bitmap / picture optimal cycles (test_pict_optimal_one_cycle.py)",
            "reason": "HomCloud provides grid/pixel-specific graph search algorithms for bitmap images; tda-wasm volumeOptimalCycles operates on simplicial triangulations of domains in R^n"
        },
        {
            "feature": "Graph-only optimal cycles (test_graph_optimal_one_cycle.py)",
            "reason": "1-dimensional network flow cycle algorithm on abstract graphs without higher dimensional filling volumes"
        },
        {
            "feature": "Tightened subvolume finder with linear programming solver integration",
            "reason": "HomCloud supports subvolume tightening via external LP solvers (PuLP/COIN/CPLEX); tda-wasm uses exact combinatorial merge-tree volume optimization without external LP dependencies"
        }
    ]
}

with open(f"{OUT_DIR}/MANIFEST.json", "w") as f:
    json.dump(manifest, f, indent=2)

print(f"HomCloud harvested successfully: {len(optimal_volume_cases)} cases")
