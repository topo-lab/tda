#!/usr/bin/env python3
"""The headline table of RESULTS.md from results.json (written by compare.py).

    python headline.py results.json

Median milliseconds of each method in the run on the build before the flat
API and in the run on the flat API build, with the ratio Python median / ours
of the same run (> 1 = topolab TDA faster); the before run also had the merged
`*Flat` twins, shown beside the object form.
"""
import json, sys
d = json.load(open(sys.argv[1]))
idx = {}
for side in ("before", "after"):
    for r in d[side]["rows"]:
        idx[(side, r["group"], r["ours"], r["py"])] = r
def f(x):
    if x is None: return "-"
    if x >= 1000: return f"{x:,.0f}"
    if x >= 100: return f"{x:.0f}"
    if x >= 10: return f"{x:.1f}"
    return f"{x:.2f}"
def cell(side, g, ours, py):
    r = idx.get((side, g, ours, py))
    if not r: return None
    return f"{f(r['ours_median'])} ({r['ratio_median']:.2f}x)"
ROWS = [
 ("`computeRipsComplex`", "rips_tree", "computeRipsComplex", "computeRipsComplexFlat", "gudhi.rips.filtration"),
 ("`computeRipsComplexFromDistanceMatrix`", "rips_tree_dm", "computeRipsComplexFromDistanceMatrix", None, "gudhi.rips_dm.filtration"),
 ("`computeRipsPipeline`", "rips_tree", "computeRipsPipeline", None, "gudhi.rips.persistence"),
 ("`computeRipsPipeline(..., { withSimplices: true })`", "rips_tree", "computeRipsPipeline:withSimplices", None, "gudhi.rips.filtration+persistence"),
 ("`buildRipsComplexHandle`", "rips_tree", "buildRipsComplexHandle", None, "gudhi.rips.tree"),
 ("`computePersistence`", "persistence", "computePersistence", "computePersistenceFlat", "gudhi.st.persistence"),
 ("`computeBettiNumbers`", "persistence", "computeBettiNumbers", None, "gudhi.st.betti"),
 ("`computeBettiCurve`", "persistence", "computeBettiCurve", None, "gudhi.st.betticurve"),
 ("`computeCubicalComplex2D`", "cubical_cells_2d", "computeCubicalComplex2D", None, "gudhi.cubical.cells"),
 ("`computeCubicalComplex` (3D)", "cubical_cells_3d", "computeCubicalComplex", None, "gudhi.cubical.cells"),
 ("`computeWeightedAlphaComplex`", "alpha", "computeWeightedAlphaComplex", "computeWeightedAlphaComplexFlat", "gudhi.alpha.fast.filtration"),
 ("`computeKFoldCoverComplex`", "kfold", "computeKFoldCoverComplex", "computeKFoldCoverComplexFlat", "rhomboid.fslices"),
 ("`computeVolumeOptimalCycle` (alpha + VOC)", "voc", "computeVolumeOptimalCycle", None, "homcloud.phtrees.one"),
]
print("| Method | Size | Python median (before / after run) | Before: object form | Before: `*Flat` twin | After |")
print("|---|---|---:|---:|---:|---:|")
for name, g, ours, twin, py in ROWS:
    for size in ("S", "L"):
        gid = f"{g}.{size}"
        rb = idx.get(("before", gid, ours, py)); ra = idx.get(("after", gid, ours, py))
        if not ra: continue
        pyb = f(rb["py_median"]) if rb else "-"
        pya = f(ra["py_median"])
        tw = cell("before", gid, twin, py) if twin else ""
        print(f"| {name} | {size} | {pyb} / {pya} | {cell('before', gid, ours, py) or '-'} | {tw or ''} | {cell('after', gid, ours, py)} |")
