#!/usr/bin/env python3
"""
Harvest test cases from Hera (bottleneck and wasserstein).
Outputs:
  test/fixtures/upstream/hera/
    bottleneck_simple.json
    bottleneck_files.json
    wasserstein_simple.json
    wasserstein_files.json
    MANIFEST.json
"""

import json
import math
import os
import subprocess

REPO_URL = "https://github.com/anigmetov/hera"
# Get git commit hash of clones/hera
cmd = ["git", "-C", "research/rust-port-2026-10/37-upstream-tests/gemini-tdalibs/clones/hera", "rev-parse", "HEAD"]
COMMIT = subprocess.check_output(cmd).decode().strip()
LICENSE = "BSD-3-Clause / GPL-3.0"

OUT_DIR = "test/fixtures/upstream/hera"
os.makedirs(OUT_DIR, exist_ok=True)

def parse_val(s):
    s = s.strip().lower()
    if s in ("inf", "+inf"):
        return float("inf")
    if s == "-inf":
        return float("-inf")
    return float(s)

def read_diagram(path):
    pairs = []
    with open(path, "r") as f:
        for line in f:
            parts = line.strip().split()
            if not parts:
                continue
            b = parse_val(parts[0])
            d = parse_val(parts[1])
            pairs.extend([b, d])
    return pairs

def is_valid_diagram(pairs):
    for i in range(0, len(pairs), 2):
        b = pairs[i]
        d = pairs[i + 1]
        if math.isnan(b) or math.isnan(d):
            return False
        if b > d:
            return False
        if math.isinf(b) and b > 0:
            return False
        if math.isinf(d) and d < 0:
            return False
    return True

# 1. Bottleneck simple cases
bottleneck_simple = {
    "empty_vs_empty": {
        "diagram_a": [],
        "diagram_b": [],
        "expected": 0.0,
        "tolerance": 0.0
    },
    "empty_vs_single": {
        "diagram_a": [1.0, 2.0],
        "diagram_b": [],
        "expected": 0.5,
        "tolerance": 1e-12
    },
    "two_single_1": {
        "diagram_a": [10.0, 20.0],
        "diagram_b": [13.0, 19.0],
        "expected": 3.0,
        "tolerance": 1e-12
    },
    "two_single_2": {
        "diagram_a": [10.0, 20.0],
        "diagram_b": [130.0, 138.0],
        "expected": 5.0,
        "tolerance": 1e-12
    },
    "two_points_at_inf": {
        "diagram_a": [1.0, "inf"],
        "diagram_b": [2.0, "inf"],
        "expected": 1.0,
        "tolerance": 1e-12
    },
    "finite_and_inf": {
        "diagram_a": [10.0, 20.0, 1.0, "inf"],
        "diagram_b": [13.0, 19.0, 2.0, "inf"],
        "expected": 3.0,
        "tolerance": 1e-12
    },
    "inf_mismatch_no_finite": {
        "diagram_a": [1.0, "inf"],
        "diagram_b": [2.0, "inf", 2.0, "inf"],
        "expected": "inf",
        "tolerance": 0.0
    },
    "inf_mismatch_with_finite": {
        "diagram_a": [10.0, 20.0, 1.0, "inf", 1.0, "inf"],
        "diagram_b": [13.0, 19.0, 2.0, "inf"],
        "expected": "inf",
        "tolerance": 0.0
    }
}

with open(f"{OUT_DIR}/bottleneck_simple.json", "w") as f:
    json.dump(bottleneck_simple, f, indent=2)

# 2. Bottleneck file cases
bt_data_dir = "research/rust-port-2026-10/37-upstream-tests/gemini-tdalibs/clones/hera/bottleneck/tests/data"
bt_list = f"{bt_data_dir}/test_list.txt"

bottleneck_file_cases = {}
out_of_scope_bt = []

# Select representative file pairs
sample_prefixes = [
    "test_001", "test_002", "test_010", "test_011", "test_014", "test_015", "test_016",
    "test_100", "test_101", "test_102", "test_103", "test_104", "test_105", "test_106", "test_107",
    "test_150", "test_200", "test_250", "test_300", "test_350", "test_400", "test_450", "test_500"
]

with open(bt_list, "r") as f:
    for line in f:
        tokens = line.strip().split()
        if not tokens:
            continue
        f1, f2, delta_str, ans_str = tokens[0], tokens[1], tokens[2], tokens[3]
        d1 = read_diagram(f"{bt_data_dir}/{f1}")
        d2 = read_diagram(f"{bt_data_dir}/{f2}")
        delta = float(delta_str)
        ans = parse_val(ans_str)

        if not is_valid_diagram(d1) or not is_valid_diagram(d2):
            out_of_scope_bt.append({
                "case": f"{f1}_vs_{f2}",
                "reason": "Input contains non-standard persistence coordinates (e.g. birth > death or infinite birth)"
            })
            continue

        base = f1.replace("_A", "")
        if base in sample_prefixes:
            bottleneck_file_cases[f"{f1}_vs_{f2}"] = {
                "diagram_a": ["inf" if math.isinf(x) else x for x in d1],
                "diagram_b": ["inf" if math.isinf(x) else x for x in d2],
                "delta": delta,
                "expected": "inf" if math.isinf(ans) else ans,
                "tolerance": max(delta * ans, 1e-4) if math.isfinite(ans) else 0.0
            }

with open(f"{OUT_DIR}/bottleneck_files.json", "w") as f:
    json.dump(bottleneck_file_cases, f, indent=2)

# 3. Wasserstein simple cases
wasserstein_simple = {
    "empty_vs_empty": {
        "diagram_a": [],
        "diagram_b": [],
        "order": 1.0,
        "internal_p": "infinity",
        "expected": 0.0,
        "tolerance": 0.0
    },
    "empty_vs_single_inf": {
        "diagram_a": [1.0, 2.0],
        "diagram_b": [],
        "order": 1.0,
        "internal_p": "infinity",
        "expected": 0.5,
        "tolerance": 1e-11
    },
    "empty_vs_single_p2": {
        "diagram_a": [1.0, 2.0],
        "diagram_b": [],
        "order": 1.0,
        "internal_p": 2.0,
        "expected": 1.0 / math.sqrt(2.0),
        "tolerance": 1e-11
    },
    "two_single_1_q1_pInf": {
        "diagram_a": [10.0, 20.0],
        "diagram_b": [13.0, 19.0],
        "order": 1.0,
        "internal_p": "infinity",
        "expected": 3.0,
        "tolerance": 1e-11
    },
    "two_single_1_q2_pInf": {
        "diagram_a": [10.0, 20.0],
        "diagram_b": [13.0, 19.0],
        "order": 2.0,
        "internal_p": "infinity",
        "expected": 3.0,  # sqrt(9.0)
        "tolerance": 1e-11
    },
    "two_single_1_q1_p1": {
        "diagram_a": [10.0, 20.0],
        "diagram_b": [13.0, 19.0],
        "order": 1.0,
        "internal_p": 1.0,
        "expected": 4.0,
        "tolerance": 1e-11
    },
    "two_single_1_q1_p2": {
        "diagram_a": [10.0, 20.0],
        "diagram_b": [13.0, 19.0],
        "order": 1.0,
        "internal_p": 2.0,
        "expected": math.sqrt(10.0),
        "tolerance": 1e-11
    },
    "two_single_2_q1_pInf": {
        "diagram_a": [10.0, 20.0],
        "diagram_b": [130.0, 138.0],
        "order": 1.0,
        "internal_p": "infinity",
        "expected": 9.0,
        "tolerance": 1e-11
    },
    "two_single_2_q2_pInf": {
        "diagram_a": [10.0, 20.0],
        "diagram_b": [130.0, 138.0],
        "order": 2.0,
        "internal_p": "infinity",
        "expected": math.sqrt(41.0),
        "tolerance": 1e-11
    },
    "two_single_2_q1_p1": {
        "diagram_a": [10.0, 20.0],
        "diagram_b": [130.0, 138.0],
        "order": 1.0,
        "internal_p": 1.0,
        "expected": 18.0,
        "tolerance": 1e-11
    },
    "two_single_2_q1_p2": {
        "diagram_a": [10.0, 20.0],
        "diagram_b": [130.0, 138.0],
        "order": 1.0,
        "internal_p": 2.0,
        "expected": 9.0 * math.sqrt(2.0),
        "tolerance": 1e-11
    },
    "differ_by_diagonal_point": {
        "diagram_a": [0.0, 1.0],
        "diagram_b": [0.0, 0.0, 0.0, 1.0],
        "order": 1.0,
        "internal_p": "infinity",
        "expected": 0.0,
        "tolerance": 1e-11
    },
    "inf_two_points": {
        "diagram_a": [1.0, "inf"],
        "diagram_b": [2.0, "inf"],
        "order": 1.0,
        "internal_p": "infinity",
        "expected": 1.0,
        "tolerance": 1e-11
    },
    "inf_and_finite": {
        "diagram_a": [10.0, 20.0, 1.0, "inf"],
        "diagram_b": [13.0, 19.0, 2.0, "inf"],
        "order": 1.0,
        "internal_p": "infinity",
        "expected": 4.0,  # 1.0 + 3.0
        "tolerance": 1e-11
    }
}

with open(f"{OUT_DIR}/wasserstein_simple.json", "w") as f:
    json.dump(wasserstein_simple, f, indent=2)

# 4. Wasserstein file cases
wass_data_dir = "research/rust-port-2026-10/37-upstream-tests/gemini-tdalibs/clones/hera/wasserstein/tests"
wass_list = f"{wass_data_dir}/data/test_list.txt"

wasserstein_file_cases = {}
out_of_scope_wass = []

with open(wass_list, "r") as f:
    for line in f:
        tokens = line.strip().split()
        if not tokens:
            continue
        f1, f2, q_str, p_str, ans_str = tokens[0], tokens[1], tokens[2], tokens[3], tokens[4]
        d1 = read_diagram(f"{wass_data_dir}/{f1}")
        d2 = read_diagram(f"{wass_data_dir}/{f2}")
        q = float(q_str)
        p_val = float(p_str)
        internal_p = "infinity" if p_val == -1.0 else p_val
        ans = parse_val(ans_str)

        name = f"{os.path.basename(f1)}_vs_{os.path.basename(f2)}_q{int(q)}_p{p_str}"

        if not is_valid_diagram(d1) or not is_valid_diagram(d2):
            out_of_scope_wass.append({
                "case": name,
                "reason": "Diagram contains non-standard persistence coordinates (e.g. -inf inf or birth > death)"
            })
            continue

        wasserstein_file_cases[name] = {
            "diagram_a": ["inf" if math.isinf(x) else x for x in d1],
            "diagram_b": ["inf" if math.isinf(x) else x for x in d2],
            "order": q,
            "internal_p": internal_p,
            "expected": "inf" if math.isinf(ans) else ans,
            "tolerance": max(0.01 * ans, 1e-4) if math.isfinite(ans) else 0.0
        }

with open(f"{OUT_DIR}/wasserstein_files.json", "w") as f:
    json.dump(wasserstein_file_cases, f, indent=2)

# 5. MANIFEST.json
manifest = {
    "package": "hera",
    "repository": REPO_URL,
    "commit": COMMIT,
    "license": LICENSE,
    "sources": [
        "bottleneck/tests/test_hera_bottleneck.cpp",
        "bottleneck/tests/data/test_list.txt",
        "wasserstein/tests/test_hera_wasserstein.cpp",
        "wasserstein/tests/data/test_list.txt"
    ],
    "cases": {
        "bottleneck_simple": {
            "file": "bottleneck_simple.json",
            "count": len(bottleneck_simple),
            "description": "Basic unit test cases from test_hera_bottleneck.cpp testing empty, single point, and essential ray pairs"
        },
        "bottleneck_files": {
            "file": "bottleneck_files.json",
            "count": len(bottleneck_file_cases),
            "description": "Representative diagram pairs from bottleneck/tests/data/test_list.txt"
        },
        "wasserstein_simple": {
            "file": "wasserstein_simple.json",
            "count": len(wasserstein_simple),
            "description": "Basic unit test cases from test_hera_wasserstein.cpp testing orders q=1,2 and internal metrics p=1,2,inf"
        },
        "wasserstein_files": {
            "file": "wasserstein_files.json",
            "count": len(wasserstein_file_cases),
            "description": "Benchmark diagram pairs from wasserstein/tests/data/test_list.txt (test_5, test_100, test_diag)"
        }
    },
    "tolerances": {
        "bottleneck_exact": "1e-12 for analytic cases, delta * answer (approx 0.01 relative) for Hera file cases computed by auction",
        "wasserstein_exact": "1e-11 for analytic single-point cases, 0.01 relative for Hera file cases computed by Hera auction with delta=0.01"
    },
    "out_of_scope": [
        {
            "category": "DIPHA binary format (.pd.dipha)",
            "reason": "tda-wasm accepts persistence diagrams as numeric arrays/typed arrays, not DIPHA binary files"
        },
        {
            "category": "Synthetic diagrams with non-standard persistence coordinates",
            "reason": "Cases in test_inf_1, test_inf_2, test_inf_3 and test_005, test_009 contain negative infinite births (-inf), birth > death, or infinite finite swap, which violate standard persistent homology axioms (birth < +inf, death > -inf, birth <= death)",
            "count": len(out_of_scope_bt) + len(out_of_scope_wass)
        }
    ]
}

with open(f"{OUT_DIR}/MANIFEST.json", "w") as f:
    json.dump(manifest, f, indent=2)

print(f"Hera harvested successfully:")
print(f"  Bottleneck simple: {len(bottleneck_simple)}")
print(f"  Bottleneck files: {len(bottleneck_file_cases)}")
print(f"  Wasserstein simple: {len(wasserstein_simple)}")
print(f"  Wasserstein files: {len(wasserstein_file_cases)}")
print(f"  Out of scope: {len(out_of_scope_bt) + len(out_of_scope_wass)}")
