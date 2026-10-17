#!/usr/bin/env python3
"""
Harvest test cases from giotto-tda (Vietoris-Rips, Cubical, BettiCurve, Landscape, Distances).
Outputs:
  test/fixtures/upstream/giotto_tda/
    simplicial_vrp.json
    cubical.json
    diagram_representations.json
    distances.json
    MANIFEST.json
"""

import json
import os
import subprocess

REPO_URL = "https://github.com/giotto-ai/giotto-tda"
cmd = ["git", "-C", "research/rust-port-2026-10/37-upstream-tests/gemini-tdalibs/clones/giotto-tda", "rev-parse", "HEAD"]
COMMIT = subprocess.check_output(cmd).decode().strip()
LICENSE = "AGPL-3.0"

OUT_DIR = "test/fixtures/upstream/giotto_tda"
os.makedirs(OUT_DIR, exist_ok=True)

# 1. Simplicial Vietoris-Rips persistence
simplicial_vrp = {
    "test_vrp_5_points": {
        "description": "5 2D point cloud from gtda/homology/tests/test_simplicial.py",
        "points": [
            2.0, 2.47942554,
            2.47942554, 2.84147098,
            2.98935825, 2.79848711,
            2.79848711, 2.41211849,
            2.41211849, 1.92484888
        ],
        "d": 2,
        "max_edge_length": 10.0,
        "expected_pairs_h0": [
            [0.0, 0.43094373],
            [0.0, 0.5117411],
            [0.0, 0.60077095],
            [0.0, 0.62186205]
        ],
        "expected_pairs_h1": [
            [0.69093919, 0.80131882]
        ],
        "tolerance": 1e-6
    },
    "test_circle_8_points": {
        "description": "8-point noisy circle sampling from gtda/homology/tests/test_simplicial.py",
        "points": [
            1.00399159, -0.00797583,
            0.70821787, 0.68571714,
            -0.73369765, -0.71298056,
            0.01110395, -1.03739883,
            -0.64968271, 0.7011624,
            0.03895963, 0.94494511,
            0.76291108, -0.68774373,
            -1.01932365, -0.05793851
        ],
        "d": 2,
        "max_edge_length": 10.0,
        "expected_pairs_h0": [
            [0.0, 0.71460640],
            [0.0, 0.71770865],
            [0.0, 0.72125185],
            [0.0, 0.73051918],
            [0.0, 0.75411671],
            [0.0, 0.81238943],
            [0.0, 0.82913971]
        ],
        "expected_pairs_h1": [
            [0.84431547, 1.82913005]
        ],
        "tolerance": 1e-6
    }
}

with open(f"{OUT_DIR}/simplicial_vrp.json", "w") as f:
    json.dump(simplicial_vrp, f, indent=2)

# 2. Cubical persistence
cubical = {
    "test_cubical_5x2": {
        "description": "5x2 2D image grid from gtda/homology/tests/test_cubical.py",
        "shape": [5, 2],
        "values": [
            2.0, 2.47942554,
            2.47942554, 2.84147098,
            2.98935825, 2.79848711,
            2.79848711, 2.41211849,
            2.41211849, 1.92484888
        ],
        "expected_pairs_h0": [
            [2.0, 2.79848711]
        ],
        "expected_pairs_h1": [],
        "tolerance": 1e-8
    }
}

with open(f"{OUT_DIR}/cubical.json", "w") as f:
    json.dump(cubical, f, indent=2)

# 3. Diagram representations (Betti curve and persistence landscape)
diagram_representations = {
    "test_betti_curve": {
        "description": "Betti curve evaluation from gtda/diagrams/tests/test_diagrams_features_representations.py",
        "diagram_h0": [0.0, 1.0, 2.0, 3.0],
        "diagram_h1": [4.0, 6.0, 2.0, 6.0],
        "grid_h0": [0.0, 0.75, 1.5, 2.25, 3.0],
        "grid_h1": [2.0, 3.0, 4.0, 5.0, 6.0],
        "expected_curve_h0": [1, 1, 0, 1, 0],
        "expected_curve_h1": [1, 1, 2, 2, 0]
    },
    "test_persistence_landscape": {
        "description": "Persistence landscape evaluation from gtda/diagrams/tests/test_diagrams_features_representations.py",
        "diagram_h0": [0.0, 1.0, 2.0, 3.0],
        "diagram_h1": [4.0, 6.0, 2.0, 6.0],
        "grid_h0": [0.0, 0.75, 1.5, 2.25, 3.0],
        "grid_h1": [2.0, 3.0, 4.0, 5.0, 6.0],
        "layers": 2,
        "expected_layers_h0": [
            [0.0, 0.25, 0.0, 0.25, 0.0],
            [0.0, 0.0, 0.0, 0.0, 0.0]
        ],
        "expected_layers_h1": [
            [0.0, 1.0, 2.0, 1.0, 0.0],
            [0.0, 0.0, 0.0, 1.0, 0.0]
        ],
        "tolerance": 1e-12
    }
}

with open(f"{OUT_DIR}/diagram_representations.json", "w") as f:
    json.dump(diagram_representations, f, indent=2)

# 4. Distances (bottleneck amplitudes and pairwise distances)
distances = {
    "bottleneck_amplitudes": {
        "description": "Bottleneck amplitude test cases from gtda/diagrams/tests/test_diagrams_distance.py",
        "diagram_0": {
            "h0": [0.0, 1.0],
            "h1": [0.0, 4.0],
            "expected_h0_ampl": 0.5,
            "expected_h1_ampl": 2.0
        },
        "diagram_1": {
            "h0": [0.0, 2.0, 0.0, 1.0],
            "h1": [],
            "expected_h0_ampl": 1.0,
            "expected_h1_ampl": 0.0
        },
        "diagram_2": {
            "h0": [3.0, 3.5],
            "h1": [5.0, 9.0],
            "expected_h0_ampl": 0.25,
            "expected_h1_ampl": 2.0
        },
        "tolerance": 1e-12
    }
}

with open(f"{OUT_DIR}/distances.json", "w") as f:
    json.dump(distances, f, indent=2)

manifest = {
    "package": "giotto-tda",
    "repository": REPO_URL,
    "commit": COMMIT,
    "license": LICENSE,
    "sources": [
        "gtda/homology/tests/test_simplicial.py",
        "gtda/homology/tests/test_cubical.py",
        "gtda/diagrams/tests/test_diagrams_features_representations.py",
        "gtda/diagrams/tests/test_diagrams_distance.py"
    ],
    "cases": {
        "simplicial_vrp": {
            "file": "simplicial_vrp.json",
            "count": len(simplicial_vrp),
            "description": "Vietoris-Rips persistence diagram cases (5-point set and 8-point noisy circle)"
        },
        "cubical": {
            "file": "cubical.json",
            "count": len(cubical),
            "description": "Cubical persistent homology on 2D grids (5x2 grid)"
        },
        "diagram_representations": {
            "file": "diagram_representations.json",
            "count": len(diagram_representations),
            "description": "Betti curve and persistence landscape functional representations evaluated across homological dimensions"
        },
        "distances": {
            "file": "distances.json",
            "count": len(distances["bottleneck_amplitudes"]),
            "description": "Diagram bottleneck amplitudes across homology dimensions"
        }
    },
    "tolerances": {
        "vrp_diagrams": "1e-6 relative / absolute tolerance due to single-precision float32 in upstream Ripser engine",
        "cubical_exact": "1e-8 for cubical grid persistence",
        "representations_exact": "Exact equality for Betti curves, 1e-12 for persistence landscapes",
        "bottleneck_exact": "1e-12 for bottleneck amplitudes"
    },
    "out_of_scope": [
        {
            "feature": "Periodic cubical complexes (periodic_dimensions=[True, True])",
            "reason": "Periodic boundary conditions on cubical complexes are not exposed in the standard tda-wasm cubicalPersistence API"
        },
        {
            "feature": "Graph geodesic distance and transition matrices (gtda/graphs)",
            "reason": "Graph-based preprocessing transformers are scikit-learn pipeline utilities outside the core TDA engine"
        },
        {
            "feature": "Time series Takens embedding (gtda/time_series)",
            "reason": "Delay coordinate embedding estimators are preprocessing steps outside tda-wasm"
        },
        {
            "feature": "Complex polynomials / Silhouettes / Heat kernel representations",
            "reason": "giotto-tda specific diagram feature transformers not part of tda-wasm functional representations"
        }
    ]
}

with open(f"{OUT_DIR}/MANIFEST.json", "w") as f:
    json.dump(manifest, f, indent=2)

print(f"giotto-tda harvested successfully:")
print(f"  VRP cases: {len(simplicial_vrp)}")
print(f"  Cubical cases: {len(cubical)}")
print(f"  Representations: {len(diagram_representations)}")
print(f"  Distances: {len(distances['bottleneck_amplitudes'])}")
