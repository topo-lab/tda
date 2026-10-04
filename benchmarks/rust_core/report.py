#!/usr/bin/env python3
"""Merge results_py.json and results_js.json into a Markdown table.

Every row also checks its diagram summary against the Rust core's for the
same case: pair counts per dimension must match exactly; total finite
persistence must match to 1e-6 relative (float32 libraries differ in the
seventh digit).
"""
import json
import math
import pathlib

HERE = pathlib.Path(__file__).resolve().parent
py = json.loads((HERE / "results_py.json").read_text())
js = json.loads((HERE / "results_js.json").read_text())

CASES = [
    ("rips2d_200_complete", "Rips, 200 random 2D points, threshold 2.0 (complete), H0-H1"),
    ("rips2d_1000_t015", "Rips, 1000 random 2D points, threshold 0.15, H0-H1"),
    ("rips3d_sphere500_t05_H2", "Rips, 500-point noisy sphere, threshold 0.5, H0-H2"),
    ("rips2d_circle800_inf", "Rips, 800-point noisy circle, no threshold (enclosing radius), H0-H1"),
    ("cubical_256", "Cubical 2D, 256x256 uniform noise"),
    ("cubical_1024", "Cubical 2D, 1024x1024 smooth field"),
    ("volume_64_noise", "Cubical 3D, 64^3 uniform noise"),
    ("volume_64_smooth", "Cubical 3D, 64^3 smooth field"),
]


def counts(summary):
    return {d: (v["finite"], v["essential"]) for d, v in summary.items()}


def check(rec, ref, label):
    if "result" not in rec or ref is None:
        return ""
    if "wrong output" in label:
        return "wrong diagram (see note)"
    a, b = rec["result"], ref
    if counts(a) != counts(b):
        return "DIFFERENT counts"
    for d in b:
        x, y = float(a[d]["total_persistence"]), float(b[d]["total_persistence"])
        if not math.isclose(x, y, rel_tol=1e-6, abs_tol=1e-9):
            return "DIFFERENT persistence"
    return "same"


print("| Case | Implementation | Runtime | min (ms) | median (ms) | runs | diagram vs Rust core |")
print("|---|---|---|---:|---:|---:|---|")
for key, title in CASES:
    rows = []
    for label, rec in js["results"].get(key, {}).items():
        rows.append((label, "wasm (Node %s)" % js["node"], rec))
    for label, rec in py["results"].get(key, {}).items():
        rows.append((label, "native (Python %s)" % py["python"], rec))
    rows.sort(key=lambda r: r[2]["min_ms"])
    # The reference summary: the Rust core row with the same construction.
    refs = {lab: rec["result"] for lab, _, rec in rows if lab.startswith("Rust core")}
    first = True
    for label, runtime, rec in rows:
        if "(V)" in label or " V " in label:
            ref = refs.get("Rust core V (wasm)")
        else:
            ref = refs.get("Rust core T (wasm)") or refs.get("Rust core (wasm)")
        name = f"**{label}**" if label.startswith("Rust core") else label
        print(f"| {title if first else ''} | {name} | {runtime} | {rec['min_ms']:.2f} | {rec['median_ms']:.2f} | {rec['runs']} | {check(rec, ref, label)} |")
        first = False
