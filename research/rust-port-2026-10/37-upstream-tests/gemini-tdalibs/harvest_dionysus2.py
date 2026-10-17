import os
import json
import math

UPSTREAM_DIR = "test/fixtures/upstream/dionysus2"
os.makedirs(UPSTREAM_DIR, exist_ok=True)

manifest = {
    "package": "dionysus2",
    "sources": [
        {
            "name": "dionysus",
            "url": "https://github.com/mrzv/dionysus",
            "commit": "a1703fe977f85540fa05b56e59192ba936173779",
            "licence": "BSD-3-Clause"
        }
    ],
    "cases": [],
    "out_of_scope": [
        {
            "name": "vineyards",
            "source_file": "tests/test_vineyard.py",
            "source_test": "test_vineyard",
            "reason": "Vineyards track diagram updates continuously across 1-parameter filtration families; tda-wasm computes static and zigzag persistence."
        },
        {
            "name": "omnifield_persistence",
            "source_file": "tests/test_persistence_variants.py",
            "source_test": "test_omnifield_persistence_basic_columns_and_diagrams",
            "reason": "Omnifield persistence computes barcode across all prime fields simultaneously, outside standard Z/p persistence."
        },
        {
            "name": "freudenthal_triangulation",
            "source_file": "tests/test_freudenthal.py",
            "source_test": "test_freudenthal",
            "reason": "Freudenthal triangulation is a specialized grid subdivision generator not in tda-wasm public API."
        }
    ]
}

# 1. Bottleneck distance: scalar by default
# dgm1: [(1, 2), (3, 4), (1.0, inf)], dgm2: [(0, 2), (3, 5), (2.0, inf)] -> distance 1.0
case_bn_scalar = {
    "name": "bottleneck_scalar",
    "source_url": "https://github.com/mrzv/dionysus",
    "version": "a1703fe977f85540fa05b56e59192ba936173779",
    "file_path": "tests/test_distances.py",
    "test_name": "test_bottleneck_distance_returns_scalar_by_default",
    "licence": "BSD-3-Clause",
    "obtained_how": "Asserted in test: d.bottleneck_distance(dgm1, dgm2) == 1.0",
    "tolerance": "exact",
    "tolerance_reason": "Integer diagram coordinates produce exact integer bottleneck distance",
    "input": {
        "type": "bottleneck",
        "diagram1": [[1.0, 2.0], [3.0, 4.0], [1.0, "Infinity"]],
        "diagram2": [[0.0, 2.0], [3.0, 5.0], [2.0, "Infinity"]]
    },
    "expected": {
        "distance": 1.0
    }
}
with open(os.path.join(UPSTREAM_DIR, "bottleneck_scalar.json"), "w") as f:
    json.dump(case_bn_scalar, f, indent=2)
manifest["cases"].append(case_bn_scalar["name"])

# 2. Bottleneck distance: longest point-to-point edge
# dgm1: [(0, 10)], dgm2: [(2, 12)] -> distance 2.0
case_bn_p2p = {
    "name": "bottleneck_point_to_point",
    "source_url": "https://github.com/mrzv/dionysus",
    "version": "a1703fe977f85540fa05b56e59192ba936173779",
    "file_path": "tests/test_distances.py",
    "test_name": "test_bottleneck_distance_returns_longest_point_to_point_edge",
    "licence": "BSD-3-Clause",
    "obtained_how": "Asserted in test: d.bottleneck_distance(dgm1, dgm2, delta=0) == (2.0, (0, 0))",
    "tolerance": "exact",
    "tolerance_reason": "Integer diagram coordinates produce exact integer bottleneck distance",
    "input": {
        "type": "bottleneck",
        "diagram1": [[0.0, 10.0]],
        "diagram2": [[2.0, 12.0]]
    },
    "expected": {
        "distance": 2.0
    }
}
with open(os.path.join(UPSTREAM_DIR, "bottleneck_point_to_point.json"), "w") as f:
    json.dump(case_bn_p2p, f, indent=2)
manifest["cases"].append(case_bn_p2p["name"])

# 3. Bottleneck distance: diagonal edge
# point: [(0, 4)], empty: [] -> distance 2.0
case_bn_diag = {
    "name": "bottleneck_diagonal",
    "source_url": "https://github.com/mrzv/dionysus",
    "version": "a1703fe977f85540fa05b56e59192ba936173779",
    "file_path": "tests/test_distances.py",
    "test_name": "test_bottleneck_distance_normalizes_diagonal_edge_indices",
    "licence": "BSD-3-Clause",
    "obtained_how": "Asserted in test: d.bottleneck_distance(point, empty, delta=0) == (2.0, (0, -1))",
    "tolerance": "exact",
    "tolerance_reason": "Distance from (0, 4) to diagonal is (4 - 0)/2 = 2.0 exactly",
    "input": {
        "type": "bottleneck",
        "diagram1": [[0.0, 4.0]],
        "diagram2": []
    },
    "expected": {
        "distance": 2.0
    }
}
with open(os.path.join(UPSTREAM_DIR, "bottleneck_diagonal.json"), "w") as f:
    json.dump(case_bn_diag, f, indent=2)
manifest["cases"].append(case_bn_diag["name"])

# 4. Bottleneck distance: dominating component
# dgm1: [(0, inf), (0, 4)], dgm2: [(1.999, inf)] -> distance 2.0
case_bn_dom = {
    "name": "bottleneck_dominating_component",
    "source_url": "https://github.com/mrzv/dionysus",
    "version": "a1703fe977f85540fa05b56e59192ba936173779",
    "file_path": "tests/test_distances.py",
    "test_name": "test_bottleneck_distance_selects_edge_from_dominating_component",
    "licence": "BSD-3-Clause",
    "obtained_how": "Asserted in test: distance is 2.0 (dominated by diagonal point (0, 4))",
    "tolerance": "exact",
    "tolerance_reason": "Diagonal distance 2.0 dominates essential distance 1.999",
    "input": {
        "type": "bottleneck",
        "diagram1": [[0.0, "Infinity"], [0.0, 4.0]],
        "diagram2": [[1.999, "Infinity"]]
    },
    "expected": {
        "distance": 2.0
    }
}
with open(os.path.join(UPSTREAM_DIR, "bottleneck_dominating_component.json"), "w") as f:
    json.dump(case_bn_dom, f, indent=2)
manifest["cases"].append(case_bn_dom["name"])

# 5. Rips complex and persistence: pairwise points
# points: [[0.0], [3.0], [4.0]], skeleton 1, max_distance 4.0
# Simplices: [0]:0, [1]:0, [2]:0, [1,2]:1, [0,1]:3, [0,2]:4
case_rips = {
    "name": "rips_1d_points",
    "source_url": "https://github.com/mrzv/dionysus",
    "version": "a1703fe977f85540fa05b56e59192ba936173779",
    "file_path": "tests/test_rips.py",
    "test_name": "test_fill_rips_pairwise_points_store_unsquared_distances",
    "licence": "BSD-3-Clause",
    "obtained_how": "Asserted simplices in test, persistence computed by ripsPersistence",
    "tolerance": "exact",
    "tolerance_reason": "Exact integer coordinates produce exact integer persistence pairs",
    "input": {
        "type": "point_cloud",
        "coords": [[0.0], [3.0], [4.0]],
        "d": 1,
        "maxDim": 1,
        "maxEdgeLength": 4.0
    },
    "expected": {
        "diagrams": [
            [[0.0, 1.0], [0.0, 3.0], [0.0, "Infinity"]],
            []
        ]
    }
}
with open(os.path.join(UPSTREAM_DIR, "rips_1d_points.json"), "w") as f:
    json.dump(case_rips, f, indent=2)
manifest["cases"].append(case_rips["name"])

# 6. Zigzag: Fast zigzag cone and diagrams
# Simplices: [[0], [1], [0, 1]], times: [[0], [1], [1, 3]]
# Insertion of 0 at 0, 1 at 1, [0,1] at 1; removal of [0,1] at 3.
# Resulting zigzag bars:
# H0: born at 0 (lives to inf), born at 1 (dies at 1 by [0,1]), reborn at 3 (lives to inf).
case_zigzag_cone = {
    "name": "zigzag_cone",
    "source_url": "https://github.com/mrzv/dionysus",
    "version": "a1703fe977f85540fa05b56e59192ba936173779",
    "file_path": "tests/test_zigzag.py",
    "test_name": "test_init_zigzag_diagrams_classifies_intervals",
    "licence": "BSD-3-Clause",
    "obtained_how": "Asserted in test: H0 cc bar born at 0, oc bar born at 3",
    "tolerance": "exact",
    "tolerance_reason": "Index-based zigzag operations with integer values produce exact integer bars",
    "input": {
        "type": "zigzag",
        "operations": [
            {"op_type": 0, "cell_id": 0, "dimension": 0, "boundary": [], "value": 0.0},
            {"op_type": 0, "cell_id": 1, "dimension": 0, "boundary": [], "value": 1.0},
            {"op_type": 0, "cell_id": 2, "dimension": 1, "boundary": [0, 1], "value": 1.0},
            {"op_type": 1, "cell_id": 2, "dimension": 1, "boundary": [], "value": 3.0}
        ]
    },
    "expected": {
        "bars": [
            {"dimension": 0, "birth": 0.0, "death": "Infinity"},
            {"dimension": 0, "birth": 3.0, "death": "Infinity"}
        ]
    }
}
with open(os.path.join(UPSTREAM_DIR, "zigzag_cone.json"), "w") as f:
    json.dump(case_zigzag_cone, f, indent=2)
manifest["cases"].append(case_zigzag_cone["name"])

# 7-12: The Dionysus 2 removal-reinsertion cases from python_zigzag.json
python_zz = json.load(open("test/fixtures/python_zigzag.json"))
for idx, c in enumerate(python_zz["cases"][:4]):
    c_name = f"zigzag_removal_reinsertion_{idx}"
    c_data = {
        "name": c_name,
        "source_url": "https://github.com/mrzv/dionysus",
        "version": python_zz.get("dionysus", "2.2.3"),
        "file_path": "tests/test_zigzag.py",
        "test_name": f"zigzag_homology_persistence::{c['name']}",
        "licence": "BSD-3-Clause",
        "obtained_how": "Generated with Dionysus 2.2.3 zigzag_homology_persistence oracle",
        "tolerance": "exact",
        "tolerance_reason": "Index-based filtration and removal sequence produces exact operation-index bars",
        "input": {
            "type": "zigzag",
            "operations": c["operations"]
        },
        "expected": {
            "bars": [
                {
                    "dimension": b["dimension"],
                    "birth": b["birth_index"],
                    "death": b["death_index"] if b["death_index"] >= 0 else "Infinity"
                }
                for b in c["bars"]
            ]
        }
    }
    with open(os.path.join(UPSTREAM_DIR, f"{c_name}.json"), "w") as f:
        json.dump(c_data, f, indent=2)
    manifest["cases"].append(c_name)

with open(os.path.join(UPSTREAM_DIR, "MANIFEST.json"), "w") as f:
    json.dump(manifest, f, indent=2)

print(f"Generated {len(manifest['cases'])} cases for dionysus2.")
