#!/usr/bin/env python3
"""
Harvest test cases from persim (bottleneck, wasserstein, landscapes, images).
Outputs:
  test/fixtures/upstream/persim/
    distances.json
    landscapes.json
    images.json
    MANIFEST.json
    DISAGREEMENTS.md
"""

import json
import math
import os
import subprocess
import numpy as np

REPO_URL = "https://github.com/scikit-tda/persim"
cmd = ["git", "-C", "research/rust-port-2026-10/37-upstream-tests/gemini-tdalibs/clones/persim", "rev-parse", "HEAD"]
COMMIT = subprocess.check_output(cmd).decode().strip()
LICENSE = "MIT"

OUT_DIR = "test/fixtures/upstream/persim"
os.makedirs(OUT_DIR, exist_ok=True)

# 1. Distances (bottleneck and Wasserstein)
distances = {
    "bottleneck": {
        "test_single": {
            "diagram_a": [0.5, 1.0],
            "diagram_b": [0.5, 1.1],
            "expected": 0.1,
            "tolerance": 1e-12
        },
        "test_some": {
            "diagram_a": [0.5, 1.0, 0.6, 1.1],
            "diagram_b": [0.5, 1.1, 0.6, 1.3],
            "expected": 0.2,
            "tolerance": 1e-12
        },

        "test_different_size": {
            "diagram_a": [0.5, 1.0, 0.6, 1.1],
            "diagram_b": [0.5, 1.1],
            "expected": 0.25,
            "tolerance": 1e-12
        },
        "test_2x2_bisect_bug": {
            "diagram_a": [6.0, 9.0, 6.0, 8.0],
            "diagram_b": [4.0, 10.0, 9.0, 10.0],
            "expected": 2.0,
            "tolerance": 1e-12
        },
        "test_one_empty": {
            "diagram_a": [1.0, 2.0],
            "diagram_b": [],
            "expected": 0.5,
            "tolerance": 1e-12
        },
        "test_repeated": {
            "diagram_a": [0.0, 1.0, 0.0, 1.0],
            "diagram_b": [0.0, 1.0],
            "expected": 0.5,
            "tolerance": 1e-12
        },
        "test_one_diagonal": {
            "diagram_a": [0.0, 10.0],
            "diagram_b": [5.0, 5.0],
            "expected": 5.0,
            "tolerance": 1e-12
        },
        "test_matching_unambiguous": {
            "diagram_a": [0.0, 1.0, 0.0, 2.0],
            "diagram_b": [0.0, 1.1, 0.0, 2.1],
            "expected": 0.1,
            "tolerance": 1e-12
        }
    },
    "wasserstein": {
        "test_single": {
            "diagram_a": [0.5, 1.0],
            "diagram_b": [0.5, 1.1],
            "order": 1.0,
            "internal_p": 2.0,
            "expected": 0.1,
            "tolerance": 1e-12
        },
        "test_some": {
            "diagram_a": [0.6, 1.1, 0.5, 1.0],
            "diagram_b": [0.5, 1.1, 0.6, 1.3],
            "order": 1.0,
            "internal_p": 2.0,
            "expected": 0.3,
            "tolerance": 1e-12
        },
        "test_one_empty": {
            "diagram_a": [1.0, 2.0],
            "diagram_b": [],
            "order": 1.0,
            "internal_p": 2.0,
            "expected": math.sqrt(2.0) / 2.0,
            "tolerance": 1e-12
        },
        "test_repeated": {
            "diagram_a": [0.0, 10.0, 0.0, 10.0],
            "diagram_b": [0.0, 10.0],
            "order": 1.0,
            "internal_p": 2.0,
            "expected": 5.0 * math.sqrt(2.0),
            "tolerance": 1e-12
        }
    }
}

with open(f"{OUT_DIR}/distances.json", "w") as f:
    json.dump(distances, f, indent=2)

# 2. Landscapes
landscapes = {
    "bubenik_paper": {
        "diagram": [1.0, 5.0, 2.0, 8.0, 3.0, 4.0, 5.0, 9.0, 6.0, 7.0],
        "grid": [1.0, 2.0, 3.0, 3.5, 4.0, 5.0, 6.0, 6.5, 7.0, 8.0, 9.0],
        "layers": 3,
        "expected": [
            [0.0, 1.0, 2.0, 1.5, 2.0, 3.0, 2.0, 1.5, 2.0, 1.0, 0.0],
            [0.0, 0.0, 1.0, 1.5, 1.0, 0.0, 1.0, 1.5, 1.0, 0.0, 0.0],
            [0.0, 0.0, 0.0, 0.5, 0.0, 0.0, 0.0, 0.5, 0.0, 0.0, 0.0]
        ],
        "tolerance": 1e-12
    },
    "docstring_example": {
        "diagram": [0.0, 3.0, 1.0, 4.0],
        "grid": [0.0, 1.0, 1.5, 2.0, 2.5, 3.0, 4.0],
        "layers": 2,
        "expected": [
            [0.0, 1.0, 1.5, 1.0, 1.5, 1.0, 0.0],
            [0.0, 0.0, 0.5, 1.0, 0.5, 0.0, 0.0]
        ],
        "tolerance": 1e-12
    },
    "duplicate_bars": {
        "diagram": [1.0, 5.0, 1.0, 5.0, 3.0, 6.0],
        "grid": [1.0, 3.0, 4.0, 4.5, 5.0, 6.0],
        "layers": 3,
        "upstream_persim_expected": [
            [0.0, 2.0, 1.0, 1.5, 1.0, 0.0],
            [0.0, 2.0, 1.0, 1.5, 1.0, 0.0],
            [0.0, 0.0, 1.0, 0.5, 0.0, 0.0]
        ],
        "mathematical_correct_expected": [
            [0.0, 2.0, 1.0, 1.5, 1.0, 0.0],
            [0.0, 2.0, 1.0, 0.5, 0.0, 0.0],
            [0.0, 0.0, 1.0, 0.5, 0.0, 0.0]
        ],
        "tolerance": 1e-12,
        "disagreement": True
    }
}

with open(f"{OUT_DIR}/landscapes.json", "w") as f:
    json.dump(landscapes, f, indent=2)

# 3. Persistence Images
images = {
    "empty_diagram": {
        "diagram": [],
        "bounds": {
            "birthMin": 0.0,
            "birthMax": 1.0,
            "persMin": 0.0,
            "persMax": 1.0
        },
        "resolution": [10, 10],
        "expected_shape": [10, 10],
        "expected_zeros": True
    }
}

with open(f"{OUT_DIR}/images.json", "w") as f:
    json.dump(images, f, indent=2)

# 4. MANIFEST.json
manifest = {
    "package": "persim",
    "repository": REPO_URL,
    "commit": COMMIT,
    "license": LICENSE,
    "sources": [
        "test/test_distances.py",
        "test/test_landscapes.py",
        "test/test_persistence_imager.py"
    ],
    "cases": {
        "bottleneck": {
            "file": "distances.json",
            "count": len(distances["bottleneck"]),
            "description": "Bottleneck distance tests for single pairs, diagonal matching, and different size diagrams"
        },
        "wasserstein": {
            "file": "distances.json",
            "count": len(distances["wasserstein"]),
            "description": "Wasserstein distance tests (order 1, Euclidean L2 ground distance) from test_distances.py"
        },
        "landscapes": {
            "file": "landscapes.json",
            "count": len(landscapes),
            "description": "Persistence landscape exact critical evaluations from test_landscapes.py and Bubenik 2015"
        },
        "images": {
            "file": "images.json",
            "count": len(images),
            "description": "Persistence image tests from test_persistence_imager.py"
        }
    },
    "disagreements": [
        {
            "case": "duplicate_bars",
            "file": "landscapes.json",
            "description": "Persim PersLandscapeExact contains an implementation bug when handling duplicate diagram bars where it copies the full landscape curve L[-1] via L.append(L[-1]) rather than sorting pointwise values",
            "analysis": "test/fixtures/upstream/persim/DISAGREEMENTS.md"
        }
    ],
    "out_of_scope": [
        {
            "feature": "sliced_wasserstein",
            "reason": "Sliced Wasserstein distance is not part of the tda-wasm core diagram distance API"
        },
        {
            "feature": "heat_distance",
            "reason": "Heat kernel diagram distance is not part of the tda-wasm core API"
        },
        {
            "feature": "gromov_hausdorff",
            "reason": "Modified Gromov-Hausdorff distance on persistence diagrams is not part of the tda-wasm API"
        },
        {
            "feature": "persistent_entropy",
            "reason": "Persistent entropy vectorization is not part of the tda-wasm core API"
        },
        {
            "feature": "bottleneck/wasserstein dropping non-finite death times with warning",
            "reason": "Persim strips points with infinite death time (essential classes) and warns, whereas tda-wasm preserves essential classes and strictly matches them with infinite penalties on count mismatch per topological definitions"
        },
        {
            "case": "test_diagonal",
            "reason": "Input contains a point [10.6, 10.5] with birth > death, which violates persistence diagram axioms (birth <= death)"
        }
    ]
}

with open(f"{OUT_DIR}/MANIFEST.json", "w") as f:
    json.dump(manifest, f, indent=2)

# 5. DISAGREEMENTS.md
disagreements_md = """# Disagreements: persim

## 1. `duplicate_bars` (`PersLandscapeExact` with duplicate persistence diagram pairs)

### Input
- Diagram: `[[1.0, 5.0], [1.0, 5.0], [3.0, 6.0]]`
- Evaluation grid: `[1.0, 3.0, 4.0, 4.5, 5.0, 6.0]`
- Landscape layers: 3

### Upstream Output (`persim.landscapes.PersLandscapeExact`)
- $\\lambda_1$: `[0.0, 2.0, 1.0, 1.5, 1.0, 0.0]`
- $\\lambda_2$: `[0.0, 2.0, 1.0, 1.5, 1.0, 0.0]`  *(disagrees at t=4.5: asserts 1.5)*
- $\\lambda_3$: `[0.0, 0.0, 1.0, 0.5, 0.0, 0.0]`

### Our Output (`tda.persistenceLandscape`)
- $\\lambda_1$: `[0.0, 2.0, 1.0, 1.5, 1.0, 0.0]`
- $\\lambda_2$: `[0.0, 2.0, 1.0, 0.5, 0.0, 0.0]`  *(matches definition: 0.5)*
- $\\lambda_3$: `[0.0, 0.0, 1.0, 0.5, 0.0, 0.0]`

### Mathematical Analysis
According to the mathematical definition of persistence landscapes (Bubenik 2015, *Statistical Topological Data Analysis using Persistence Landscapes*, JMLR 16, Definition 1):
For a persistence diagram $D = \\{(b_i, d_i)\\}$, the triangular tent function of each pair is:
$$f_{(b_i, d_i)}(t) = \\max\\{0, \\min(t - b_i, d_i - t)\\}$$
The $k$-th landscape $\\lambda_k(t)$ is defined pointwise as the $k$-th largest value of the multiset $\\{f_{(b_i, d_i)}(t)\\}$.

At evaluation point $t = 4.5$:
- For pair 1 $(1, 5)$: $f_{(1, 5)}(4.5) = \\max(0, \\min(3.5, 0.5)) = 0.5$.
- For pair 2 $(1, 5)$: $f_{(1, 5)}(4.5) = \\max(0, \\min(3.5, 0.5)) = 0.5$.
- For pair 3 $(3, 6)$: $f_{(3, 6)}(4.5) = \\max(0, \\min(1.5, 1.5)) = 1.5$.

The multiset of values at $t = 4.5$ is $\\{1.5, 0.5, 0.5\\}$.
- 1st largest: $\\lambda_1(4.5) = 1.5$.
- 2nd largest: $\\lambda_2(4.5) = 0.5$.
- 3rd largest: $\\lambda_3(4.5) = 0.5$.

Only **one** pair ($(3, 6)$) achieves a height $> 0.5$ at $t = 4.5$. It is impossible for both $\\lambda_1(4.5)$ and $\\lambda_2(4.5)$ to equal $1.5$.

### Root Cause in Upstream Code
In `persim/landscapes/exact.py` line 301-303:
```python
# for duplicates, add another copy of the last computed lambda
for _ in range(duplicate):
    L.append(L[-1])
    landscape_idx += 1
```
When `duplicate > 0`, persim simply duplicates the entire critical-pair piecewise-linear curve `L[-1]`. However, `L[-1]` incorporates future non-duplicate bars that appeared in layer 1 (here, $(3, 6)$). Duplicating the entire layer erroneously copies subsequent unique bars into lower layers.

Therefore, `tda-wasm` correctly matches the mathematical definition.
"""

with open(f"{OUT_DIR}/DISAGREEMENTS.md", "w") as f:
    f.write(disagreements_md.strip() + "\n")

print(f"persim harvested successfully:")
print(f"  Bottleneck cases: {len(distances['bottleneck'])}")
print(f"  Wasserstein cases: {len(distances['wasserstein'])}")
print(f"  Landscapes: {len(landscapes)}")
print(f"  Images: {len(images)}")
print(f"  Disagreements: 1 (documented in DISAGREEMENTS.md)")
