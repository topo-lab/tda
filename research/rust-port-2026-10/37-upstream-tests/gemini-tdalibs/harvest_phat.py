import os
import json

UPSTREAM_DIR = "test/fixtures/upstream/phat"
os.makedirs(UPSTREAM_DIR, exist_ok=True)

manifest = {
    "package": "phat",
    "sources": [
        {
            "name": "phat",
            "url": "https://github.com/blazs/phat",
            "commit": "ca9dc645221dcdf42ecf7bb171983b6a819a468d",
            "licence": "LGPL-3.0"
        }
    ],
    "cases": [],
    "out_of_scope": [
        {
            "name": "relative_persistence",
            "source_file": "src/relative_example.cpp",
            "source_test": "compute_relative_persistence_pairs",
            "reason": "Relative persistence modulo a subcomplex L is outside tda-wasm public API (which computes absolute persistent homology of filtered complexes and zigzags)."
        },
        {
            "name": "arbitrary_boundary_matrices",
            "source_file": "include/phat/boundary_matrix.h",
            "source_test": "boundary_matrix",
            "reason": "PHAT operates on arbitrary algebraic boundary matrices with d^2=0; tda-wasm persistence operates on filtered geometric simplicial and cubical complexes."
        }
    ]
}

# 1. single_triangle from examples/single_triangle.dat
# Simplices:
# 0: [0], 1: [1], 2: [2], 3: [0, 1], 4: [0, 2], 5: [1, 2], 6: [0, 1, 2]
# Filtrations: 0, 1, 2, 3, 4, 5, 6
case_single_triangle = {
    "name": "single_triangle",
    "source_url": "https://github.com/blazs/phat",
    "version": "ca9dc645221dcdf42ecf7bb171983b6a819a468d",
    "file_path": "examples/single_triangle.dat",
    "test_name": "examples/single_triangle_persistence_pairs.dat",
    "licence": "LGPL-3.0",
    "obtained_how": "Asserted in single_triangle_persistence_pairs.dat and confirmed by phat_cli",
    "tolerance": "exact",
    "tolerance_reason": "Combinatorial boundary matrix index reduction gives exact integer birth/death index pairs",
    "input": {
        "vertices": [0, 1, 2, 0, 1, 0, 2, 1, 2, 0, 1, 2],
        "offsets": [0, 1, 2, 3, 5, 7, 9, 12],
        "filtrations": [0, 1, 2, 3, 4, 5, 6]
    },
    "expected": {
        "diagrams": [
            [[1, 3], [2, 4], [0, "Infinity"]],
            [[5, 6]]
        ]
    }
}
with open(os.path.join(UPSTREAM_DIR, "single_triangle.json"), "w") as f:
    json.dump(case_single_triangle, f, indent=2)
manifest["cases"].append(case_single_triangle["name"])

# 2. simple_example from src/simple_example.cpp
# Simplices:
# 0: [0], 1: [1], 2: [0, 1], 3: [2], 4: [1, 2], 5: [0, 2], 6: [0, 1, 2]
case_simple_example = {
    "name": "simple_example",
    "source_url": "https://github.com/blazs/phat",
    "version": "ca9dc645221dcdf42ecf7bb171983b6a819a468d",
    "file_path": "src/simple_example.cpp",
    "test_name": "main",
    "licence": "LGPL-3.0",
    "obtained_how": "Printed by running compiled simple_example binary (Birth: 1, Death: 2; Birth: 3, Death: 4; Birth: 5, Death: 6)",
    "tolerance": "exact",
    "tolerance_reason": "Combinatorial boundary matrix index reduction gives exact integer birth/death index pairs",
    "input": {
        "vertices": [0, 1, 0, 1, 2, 1, 2, 0, 2, 0, 1, 2],
        "offsets": [0, 1, 2, 4, 5, 7, 9, 12],
        "filtrations": [0, 1, 2, 3, 4, 5, 6]
    },
    "expected": {
        "diagrams": [
            [[1, 2], [3, 4], [0, "Infinity"]],
            [[5, 6]]
        ]
    }
}
with open(os.path.join(UPSTREAM_DIR, "simple_example.json"), "w") as f:
    json.dump(case_simple_example, f, indent=2)
manifest["cases"].append(case_simple_example["name"])

# 3. tetrahedron_boundary
# 4 vertices, 6 edges, 4 triangles (2-sphere hollow boundary)
case_tetrahedron = {
    "name": "tetrahedron_boundary",
    "source_url": "https://github.com/blazs/phat",
    "version": "ca9dc645221dcdf42ecf7bb171983b6a819a468d",
    "file_path": "include/phat/algorithms/twist_reduction.h",
    "test_name": "Standard simplicial hollow tetrahedron reduction",
    "licence": "LGPL-3.0",
    "obtained_how": "Computed by phat_cli with twist/standard/chunk reduction algorithms",
    "tolerance": "exact",
    "tolerance_reason": "Index-based filtration of simplicial boundary matrix yields exact integer pairs",
    "input": {
        "vertices": [
            0, 1, 2, 3,
            0, 1,
            0, 2,
            0, 3,
            1, 2,
            1, 3,
            2, 3,
            0, 1, 2,
            0, 1, 3,
            0, 2, 3,
            1, 2, 3
        ],
        "offsets": [0, 1, 2, 3, 4, 6, 8, 10, 12, 14, 16, 19, 22, 25, 28],
        "filtrations": [0, 1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11, 12, 13]
    },
    "expected": {
        "diagrams": [
            [[1, 4], [2, 5], [3, 6], [0, "Infinity"]],
            [[7, 10], [8, 11], [9, 12]],
            [[13, "Infinity"]]
        ]
    }
}
with open(os.path.join(UPSTREAM_DIR, "tetrahedron_boundary.json"), "w") as f:
    json.dump(case_tetrahedron, f, indent=2)
manifest["cases"].append(case_tetrahedron["name"])

with open(os.path.join(UPSTREAM_DIR, "MANIFEST.json"), "w") as f:
    json.dump(manifest, f, indent=2)

print(f"Generated {len(manifest['cases'])} cases for phat.")
