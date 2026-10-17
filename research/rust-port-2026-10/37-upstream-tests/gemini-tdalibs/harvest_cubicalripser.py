import os
import json
import numpy as np
import cripser
from cripser import datasets

UPSTREAM_DIR = "test/fixtures/upstream/cubicalripser"
os.makedirs(UPSTREAM_DIR, exist_ok=True)

manifest = {
    "package": "cubicalripser",
    "sources": [
        {
            "name": "CubicalRipser_3dim",
            "url": "https://github.com/shizuo-kaji/CubicalRipser_3dim",
            "commit": "12b7693948f04ea405be68ad4bca460e41b1ea00",
            "licence": "GPL-3.0"
        },
        {
            "name": "CubicalRipser_2dim",
            "url": "https://github.com/CubicalRipser/CubicalRipser_2dim",
            "commit": "6edb9c5c50140c73dbb9db8ca0edd77f15eede81",
            "licence": "GPL-3.0"
        }
    ],
    "cases": [],
    "out_of_scope": [
        {
            "name": "4d_cubical_persistence",
            "source_file": "tests/test_4d_hole.py",
            "source_test": "test_4d_hole",
            "reason": "4D cubical complexes are outside the 1D/2D/3D scope of tda-wasm cubicalPersistence."
        },
        {
            "name": "3d_v_construction",
            "source_file": "tests/test_golden_outputs.py",
            "source_test": "3d-V",
            "reason": "tda-wasm implements vertex lower-star (V-construction) for 2D images only; 3D cubical complexes use the top-dimensional (T-construction) cubical complex."
        },
        {
            "name": "tcripser_pytorch",
            "source_file": "tcripser.py",
            "source_test": "PyTorch autograd layer",
            "reason": "PyTorch integration layer is a deep learning framework bridge outside the WebAssembly computational engine."
        }
    ]
}

def to_diagrams(ph, max_dim=2):
    out = [[] for _ in range(max_dim + 1)]
    for row in ph:
        dim = int(row[0])
        if dim > max_dim:
            continue
        b, d = float(row[1]), float(row[2])
        if b == d:
            continue
        out[dim].append([b, d if not np.isinf(d) else "Infinity"])
    return out

# 1. ring_7x7 V-construction
image_ring = np.ones((7, 7), dtype=np.float64)
image_ring[1:6, 1:6] = 0.0
image_ring[2:5, 2:5] = 1.0
ph_ring_v = cripser.compute_ph(image_ring, filtration="V", maxdim=1)
case_ring_v = {
    "name": "ring_7x7_v",
    "source_url": "https://github.com/shizuo-kaji/CubicalRipser_3dim",
    "version": "12b7693948f04ea405be68ad4bca460e41b1ea00",
    "file_path": "README.md",
    "test_name": "Quickstart example ring",
    "licence": "GPL-3.0",
    "obtained_how": "Run cripser.compute_ph(image, filtration='V', maxdim=1)",
    "tolerance": "exact",
    "tolerance_reason": "Binary values (0.0 and 1.0) on integer grid yield exact diagram pairs",
    "input": {
        "shape": [7, 7],
        "values": image_ring.flatten().tolist(),
        "construction": "V",
        "maxDim": 1
    },
    "expected": {
        "diagrams": to_diagrams(ph_ring_v, 1)
    }
}
with open(os.path.join(UPSTREAM_DIR, "ring_7x7_v.json"), "w") as f:
    json.dump(case_ring_v, f, indent=2)
manifest["cases"].append(case_ring_v["name"])

# 2. golden_1d_64
rng = np.random.default_rng(20261004)
arr1d = rng.random(64)
ph_1d = cripser.compute_ph(arr1d, filtration="V")
case_1d = {
    "name": "golden_1d_64",
    "source_url": "https://github.com/shizuo-kaji/CubicalRipser_3dim",
    "version": "12b7693948f04ea405be68ad4bca460e41b1ea00",
    "file_path": "tests/test_golden_outputs.py",
    "test_name": "1d-plain",
    "licence": "GPL-3.0",
    "obtained_how": "Run cripser.compute_ph on 64-element deterministic 1D array",
    "tolerance": "exact",
    "tolerance_reason": "1D lower-star persistence agrees exact bit-for-bit with double-precision array values",
    "input": {
        "shape": [64],
        "values": arr1d.tolist(),
        "construction": "T",
        "maxDim": 0
    },
    "expected": {
        "diagrams": to_diagrams(ph_1d, 0)
    }
}
with open(os.path.join(UPSTREAM_DIR, "golden_1d_64.json"), "w") as f:
    json.dump(case_1d, f, indent=2)
manifest["cases"].append(case_1d["name"])

# 3. golden_2d_14x11_V
arr2d = rng.random((14, 11))
ph_2d_v = cripser.compute_ph(arr2d, filtration="V", maxdim=1)
case_2d_v = {
    "name": "golden_2d_14x11_v",
    "source_url": "https://github.com/shizuo-kaji/CubicalRipser_3dim",
    "version": "12b7693948f04ea405be68ad4bca460e41b1ea00",
    "file_path": "tests/test_golden_outputs.py",
    "test_name": "2d-V-plain",
    "licence": "GPL-3.0",
    "obtained_how": "Run cripser.compute_ph(arr, filtration='V', maxdim=1)",
    "tolerance": "exact",
    "tolerance_reason": "Vertex lower-star 2D union-find filtration matches exact double-precision array values",
    "input": {
        "shape": [14, 11],
        "values": arr2d.flatten().tolist(),
        "construction": "V",
        "maxDim": 1
    },
    "expected": {
        "diagrams": to_diagrams(ph_2d_v, 1)
    }
}
with open(os.path.join(UPSTREAM_DIR, "golden_2d_14x11_v.json"), "w") as f:
    json.dump(case_2d_v, f, indent=2)
manifest["cases"].append(case_2d_v["name"])

# 4. golden_2d_14x11_T
ph_2d_t = cripser.compute_ph(arr2d, filtration="T", maxdim=1)
case_2d_t = {
    "name": "golden_2d_14x11_t",
    "source_url": "https://github.com/shizuo-kaji/CubicalRipser_3dim",
    "version": "12b7693948f04ea405be68ad4bca460e41b1ea00",
    "file_path": "tests/test_golden_outputs.py",
    "test_name": "2d-T-plain",
    "licence": "GPL-3.0",
    "obtained_how": "Run cripser.compute_ph(arr, filtration='T', maxdim=1)",
    "tolerance": "exact",
    "tolerance_reason": "Top-dimensional 2D cubical persistence matches exact double-precision array values",
    "input": {
        "shape": [14, 11],
        "values": arr2d.flatten().tolist(),
        "construction": "T",
        "maxDim": 1
    },
    "expected": {
        "diagrams": to_diagrams(ph_2d_t, 1)
    }
}
with open(os.path.join(UPSTREAM_DIR, "golden_2d_14x11_t.json"), "w") as f:
    json.dump(case_2d_t, f, indent=2)
manifest["cases"].append(case_2d_t["name"])

# 5. golden_2d_ties_12x10_V
arr2d_ties = rng.integers(0, 4, (12, 10)).astype(np.float64)
ph_2d_ties_v = cripser.compute_ph(arr2d_ties, filtration="V", maxdim=1)
case_2d_ties_v = {
    "name": "golden_2d_ties_12x10_v",
    "source_url": "https://github.com/shizuo-kaji/CubicalRipser_3dim",
    "version": "12b7693948f04ea405be68ad4bca460e41b1ea00",
    "file_path": "tests/test_golden_outputs.py",
    "test_name": "2d_ties-V-plain",
    "licence": "GPL-3.0",
    "obtained_how": "Run cripser.compute_ph(arr, filtration='V', maxdim=1)",
    "tolerance": "exact",
    "tolerance_reason": "Integer grid values yield exact integer birth and death coordinates",
    "input": {
        "shape": [12, 10],
        "values": arr2d_ties.flatten().tolist(),
        "construction": "V",
        "maxDim": 1
    },
    "expected": {
        "diagrams": to_diagrams(ph_2d_ties_v, 1)
    }
}
with open(os.path.join(UPSTREAM_DIR, "golden_2d_ties_12x10_v.json"), "w") as f:
    json.dump(case_2d_ties_v, f, indent=2)
manifest["cases"].append(case_2d_ties_v["name"])

# 6. golden_2d_ties_12x10_T
ph_2d_ties_t = cripser.compute_ph(arr2d_ties, filtration="T", maxdim=1)
case_2d_ties_t = {
    "name": "golden_2d_ties_12x10_t",
    "source_url": "https://github.com/shizuo-kaji/CubicalRipser_3dim",
    "version": "12b7693948f04ea405be68ad4bca460e41b1ea00",
    "file_path": "tests/test_golden_outputs.py",
    "test_name": "2d_ties-T-plain",
    "licence": "GPL-3.0",
    "obtained_how": "Run cripser.compute_ph(arr, filtration='T', maxdim=1)",
    "tolerance": "exact",
    "tolerance_reason": "Integer grid values yield exact integer birth and death coordinates",
    "input": {
        "shape": [12, 10],
        "values": arr2d_ties.flatten().tolist(),
        "construction": "T",
        "maxDim": 1
    },
    "expected": {
        "diagrams": to_diagrams(ph_2d_ties_t, 1)
    }
}
with open(os.path.join(UPSTREAM_DIR, "golden_2d_ties_12x10_t.json"), "w") as f:
    json.dump(case_2d_ties_t, f, indent=2)
manifest["cases"].append(case_2d_ties_t["name"])

# 7. golden_3d_7x6x5_T
arr3d = rng.random((7, 6, 5))
ph_3d_t = cripser.compute_ph(arr3d, filtration="T", maxdim=2)
case_3d_t = {
    "name": "golden_3d_7x6x5_t",
    "source_url": "https://github.com/shizuo-kaji/CubicalRipser_3dim",
    "version": "12b7693948f04ea405be68ad4bca460e41b1ea00",
    "file_path": "tests/test_golden_outputs.py",
    "test_name": "3d-T-plain",
    "licence": "GPL-3.0",
    "obtained_how": "Run cripser.compute_ph(arr, filtration='T', maxdim=2)",
    "tolerance": "exact",
    "tolerance_reason": "Top-dimensional 3D cubical persistence matches exact double-precision array values",
    "input": {
        "shape": [7, 6, 5],
        "values": arr3d.flatten().tolist(),
        "construction": "T",
        "maxDim": 2
    },
    "expected": {
        "diagrams": to_diagrams(ph_3d_t, 2)
    }
}
with open(os.path.join(UPSTREAM_DIR, "golden_3d_7x6x5_t.json"), "w") as f:
    json.dump(case_3d_t, f, indent=2)
manifest["cases"].append(case_3d_t["name"])

# 8. golden_3d_ties_7x6x5_T
arr3d_ties = rng.integers(0, 4, (7, 6, 5)).astype(np.float64)
ph_3d_ties_t = cripser.compute_ph(arr3d_ties, filtration="T", maxdim=2)
case_3d_ties_t = {
    "name": "golden_3d_ties_7x6x5_t",
    "source_url": "https://github.com/shizuo-kaji/CubicalRipser_3dim",
    "version": "12b7693948f04ea405be68ad4bca460e41b1ea00",
    "file_path": "tests/test_golden_outputs.py",
    "test_name": "3d_ties-T-plain",
    "licence": "GPL-3.0",
    "obtained_how": "Run cripser.compute_ph(arr, filtration='T', maxdim=2)",
    "tolerance": "exact",
    "tolerance_reason": "Integer grid values yield exact integer birth and death coordinates",
    "input": {
        "shape": [7, 6, 5],
        "values": arr3d_ties.flatten().tolist(),
        "construction": "T",
        "maxDim": 2
    },
    "expected": {
        "diagrams": to_diagrams(ph_3d_ties_t, 2)
    }
}
with open(os.path.join(UPSTREAM_DIR, "golden_3d_ties_7x6x5_t.json"), "w") as f:
    json.dump(case_3d_ties_t, f, indent=2)
manifest["cases"].append(case_3d_ties_t["name"])

# 9. sphere_3d_hole_5x5x5
arr_sphere = np.where(datasets.sphere((5,) * 3) <= 0.85, 0.0, 1.0)
ph_sphere = cripser.compute_ph(arr_sphere, filtration="T", maxdim=2)
case_sphere = {
    "name": "sphere_3d_hole_5x5x5",
    "source_url": "https://github.com/shizuo-kaji/CubicalRipser_3dim",
    "version": "12b7693948f04ea405be68ad4bca460e41b1ea00",
    "file_path": "tests/test_3d_hole.py",
    "test_name": "test_cripser_module_on_3d_hole",
    "licence": "GPL-3.0",
    "obtained_how": "Asserted in test: encodes hollow sphere with H0 and H2 classes; run through cripser",
    "tolerance": "exact",
    "tolerance_reason": "Binary 0.0/1.0 values yield exact integer birth and death coordinates",
    "input": {
        "shape": [5, 5, 5],
        "values": arr_sphere.flatten().tolist(),
        "construction": "T",
        "maxDim": 2
    },
    "expected": {
        "diagrams": to_diagrams(ph_sphere, 2)
    }
}
with open(os.path.join(UPSTREAM_DIR, "sphere_3d_hole_5x5x5.json"), "w") as f:
    json.dump(case_sphere, f, indent=2)
manifest["cases"].append(case_sphere["name"])

with open(os.path.join(UPSTREAM_DIR, "MANIFEST.json"), "w") as f:
    json.dump(manifest, f, indent=2)

print(f"Generated {len(manifest['cases'])} cases for cubicalripser.")
