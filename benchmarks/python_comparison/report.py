#!/usr/bin/env python3
"""Render RESULTS.md from a results/<label>.json written by run_bench.py.

    python report.py results/<label>.json [--out RESULTS.md] [--previous results/<earlier>.json]

With --previous, every row also shows the earlier run's ratios and is marked
CHANGED where the comparison itself changed (a renamed or replaced function, a
different check, a different engine behind the same name) and NEW where the
earlier run had no such comparison.

Everything numeric comes from the JSON. The only hand-written content is
INVESTIGATIONS below: what was found when a disagreement was investigated. A
disagreement with no matching entry is printed as NOT YET INVESTIGATED, so a
re-run on another build cannot silently inherit an old explanation for a new
problem.
"""
import argparse
import collections
import json
import pathlib
import re
import statistics
import subprocess
import sys

HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import cases  # noqa: E402

FASTER, SLOWER = 1.1, 1 / 1.1
SIZE_ORDER = ["S", "L", "L4000"]

# ---------------------------------------------------------------------------
# hand-written: what investigating each disagreement found. An entry covers the
# rows matched by any of its (group-id prefix, our impl id prefix, Python impl
# id prefix) patterns ("" matches everything). Rows that disagree and match no
# entry are printed as NOT YET INVESTIGATED.
# ---------------------------------------------------------------------------
INVESTIGATIONS = [
    {
        "match": [("alpha.L", "computeWeightedAlphaPipeline", "gudhi.alpha.safe"),
                  ("alpha.L", "computeAlphaComplexPersistence", "gudhi.alpha.safe"),
                  ("alpha.L", "alphaPersistence", "gudhi.alpha.safe")],
        "title": "Alpha diagram at 100,000 points against GUDHI 'safe': GUDHI 'safe' is the one that is off",
        "text": (
            "`python investigate.py alpha tmp/<label>/alpha.L 100000` compares each diagram with GUDHI's "
            "`precision='exact'` diagram (Z/2, `persistence_dim_max=True`). Ours agrees with it to 9.3e-18 and GUDHI "
            "'fast' to 6.5e-16, with the same counts in every dimension. GUDHI 'safe' does not: its pairs are up to "
            "3.05e-13 from the exact ones, and of the 172,723 finite H2 pairs that all four diagrams have, the exact "
            "one has 5 shorter than the count threshold (1e-12 of the largest finite value, 1.3e-15) where 'safe' "
            "has 4: its fifth-shortest pair is 1.37e-15 long, the exact one 1.30e-15. So this row flags an "
            "inaccuracy of GUDHI's 'safe' mode on this input (its values are up to 3.6e-9 off exact, see the next "
            "entry), not of ours. The complex half of the rows that also return the complex "
            "(`computeAlphaComplexPersistence` before the routing, `computeWeightedAlphaPipeline` with "
            "`withSimplices` after it) is the value difference explained in the next entry. (A first version of "
            "this check used "
            "`SimplexTree.persistence()`, which recomputes over Z/11 with `persistence_dim_max=False`, and showed a "
            "spurious 3.9e-7 gap on one H1 pair for every implementation; the script now reads "
            "`persistence_intervals_in_dimension` after an explicit Z/2 computation.)")
    },
    {
        # size sweep (SWEEP.md): the same at 1,000, 10,000 and 30,000 points ("alpha.n1000" is a prefix of
        # "alpha.n10000"); at the other sizes the diagrams agree
        # 0.3 (sweep-2026-10-11): `alphaPersistence` (and `:complex`) give these rows the same detail, every
        # count and deviation equal, as the 0.2 rows they continue
        "match": [("alpha.n1000", "computeWeightedAlphaPipeline", "gudhi.alpha.safe"),
                  ("alpha.n30000", "computeWeightedAlphaPipeline", "gudhi.alpha.safe"),
                  ("alpha.n1000", "alphaPersistence", "gudhi.alpha.safe"),
                  ("alpha.n30000", "alphaPersistence", "gudhi.alpha.safe")],
        "title": "Alpha diagrams at 1,000, 10,000 and 30,000 points against GUDHI 'safe' (size sweep): GUDHI 'safe' is the one that is off",
        "text": (
            "`python investigate.py alpha tmp/<label>/alpha.n1000 1000` (and `alpha.n10000 10000`, `alpha.n30000 "
            "30000`, on the three groups re-run with `run_bench.py --plan sweep --keep-tmp`) compares each diagram "
            "with GUDHI's `precision='exact'` diagram (Z/2, `persistence_dim_max=True`). Ours agrees with it to "
            "2.9e-17, 1.6e-17 and 1.4e-17 and GUDHI 'fast' to 2.9e-16, 4.2e-16 and 4.8e-16; GUDHI 'safe' is 6.6e-14, "
            "1.7e-14 and 8.9e-14 away, above the tolerance of these rows (1e-12 of the largest finite value: "
            "1.9e-14, 4.7e-15, 2.7e-15). Every diagram has the same counts in every dimension. So these rows flag "
            "an inaccuracy of GUDHI's 'safe' mode, as at 100,000 points (\"Alpha diagram at 100,000 points against "
            "GUDHI 'safe'\"), not of ours; they are the same on a0addb98 and after the size-sweep changes, which "
            "did not change a value. The complex half of the rows that also return the complex (`withSimplices`) "
            "is the value difference explained under \"Alpha complex: filtration values of near-degenerate hull "
            "simplices\".")
    },
    {
        "match": [("alpha.", "computeWeightedAlphaComplex", "gudhi.alpha."),
                  ("alpha.", "buildWeightedAlphaComplexHandle", "gudhi.alpha."),
                  ("alpha.", "computeAlphaComplexPersistence", "gudhi.alpha."),
                  ("alpha.", "computeWeightedAlphaPipeline:withSimplices", "gudhi.alpha."),
                  # 0.3 (sweep-2026-10-11): the same detail, every count and deviation equal, as the 0.2 rows
                  ("alpha.", "alphaComplex", "gudhi.alpha."),
                  ("alpha.", "alphaPersistence:complex", "gudhi.alpha.")],
        "title": "Alpha complex: filtration values of near-degenerate hull simplices (same simplices, same diagram)",
        "text": (
            "Every simplex is the same (matched by vertex set) and the diagrams agree with GUDHI's exact one (previous "
            "entry; the Pipeline rows). What differs is the value of some simplices. `investigate.py alpha` compares "
            "each value with GUDHI `precision='exact'`. At 300 points, 76 of our 7,725 values are more than 1e-12 "
            "(relative) off, at most 2.8e-9, all with squared radius >= 0.54 while the last finite death is 0.047; "
            "GUDHI 'fast' and 'safe' have none. At 100,000 points, 10,244 of our 2,889,845 values are, at most 3.0e-5 "
            "off; 7,982 of them have a squared radius above 1 (up to 7e8: near-flat tetrahedra on the convex hull and "
            "their faces, whose circumsphere is ill-conditioned) and only 250 lie below the last finite death "
            "(0.00133), at most 5.7e-11 off. In that persistence range ours is the most accurate of the three: GUDHI "
            "'fast' has 78,355 values over 1e-12 there (at most 3.6e-10) and 'safe' 55,347 (at most 3.6e-9). So our "
            "circumradius loses accuracy only on nearly degenerate simplices, which enter after every finite pair has "
            "died, and no pair moves. WASM_HONESTY.md's Precision row (\"values carry last-bit rounding\") "
            "understates the hull case (3e-5 relative). Not fixed here.")
    },
    {
        "match": [("kfold.", "", "rhomboid")],
        "title": "k-fold cover: finite vertex radii beyond the documented 3e-13 (same mosaic)",
        "text": (
            "The order-k mosaic is the same (identical vertex sets), and every radius ours reports as +Infinity is "
            "above the documented clamp bound, as WASM_HONESTY.md's degeneracy row says. The difference is in finite "
            "vertex radii. rhomboidtiling computes them with CGAL's exact-construction kernel and prints 17 "
            "significant digits, so its values are correctly rounded and the error is ours. `investigate.py kfold`: "
            "at 100 points 3 of 1,609 finite radii are more than 1e-12 off (max 4.7e-12) and 9 exceed 3e-13; at "
            "1,000 points 40 of 19,707 (max 2.9e-10) and 129 exceed 3e-13. None of them has a radius below the median; "
            "the five worst sit at squared radii 1.8 to 44 (100 points, median 0.14) and 0.16 to 25 (1,000 points, median "
            "0.031). WASM_HONESTY.md's 'k-fold cover oracle' row says radii agree 'to <= 3e-13 relative on "
            "uniform-random clouds'; that holds on its fixture clouds but not on these. The combinatorics are "
            "unaffected.")
    },
]


# Engine-routing API -> feat/fast-alpha: which earlier row a routed row continues.
PREDECESSORS = {
    "computeRipsPersistence": ["computeRipsPersistenceRipser"],
    "computeRipsPersistence:typed": ["rustRipsPersistence"],
    "computeRipsPersistenceFromDistanceMatrix": ["computeRipsPersistenceRipserFromDistanceMatrix"],
    "computeRipsPersistenceFromDistanceMatrix:typed": ["rustRipsPersistenceFromDistanceMatrix"],
    "computeCubicalPersistence:typed": ["computeCubicalPersistenceFlat", "rustCubicalPersistence3D"],
    "computeCubicalPersistence2D:typed": ["rustCubicalPersistence2D:T"],
    "computeCubicalPersistenceFromVertices2D:typed": ["computeCubicalPersistenceFromVertices2DFlat", "rustCubicalPersistence2D:V"],
    "computeRipsPipeline:withSimplices": ["computeRipsComplexPersistence"],
    "computeWeightedAlphaPipeline:withSimplices": ["computeAlphaComplexPersistence"],
}
REPLACED = {
    "computeRipsPersistenceRipser": "replaces `computeRipsPersistenceRipser` (vendored Ripser, float32); Rust core, doubles",
    "rustRipsPersistence": "replaces `rustRipsPersistence` (the separate Rust core build)",
    "computeRipsPersistenceRipserFromDistanceMatrix": "replaces `computeRipsPersistenceRipserFromDistanceMatrix` (float32); Rust core, doubles",
    "rustRipsPersistenceFromDistanceMatrix": "replaces `rustRipsPersistenceFromDistanceMatrix` (the separate Rust core build)",
    "computeCubicalPersistenceFlat": "replaces `computeCubicalPersistenceFlat` (GUDHI bitmap) and `rustCubicalPersistence3D`; Rust core",
    "rustCubicalPersistence2D:T": "replaces `rustCubicalPersistence2D` (T); Rust core inside the module",
    "computeCubicalPersistenceFromVertices2DFlat": "replaces `computeCubicalPersistenceFromVertices2DFlat` and `rustCubicalPersistence2D` (V); Rust core",
    "computeRipsComplexPersistence": "replaces the removed `computeRipsComplexPersistence`",
    "computeAlphaComplexPersistence": "replaces the removed `computeAlphaComplexPersistence`",
}
# Engine-routing API -> integrated typed-array API (integrate/engine-2026-10): the `:typed` rows continue
# the removed *Flat twins, the Rust representatives the vendored Ripser's.
PREDECESSORS.update({
    "computeRipsComplex:typed": ["computeRipsComplexFlat"],
    "computeWeightedAlphaComplex:typed": ["computeWeightedAlphaComplexFlat"],
    "computeCechComplex:typed": ["computeCechComplexFlat"],
    "computeKFoldCoverComplex:typed": ["computeKFoldCoverComplexFlat"],
    "computeRipsPersistenceWithRepresentatives": ["computeRipsPersistenceRipserWithRepresentatives"],
    "computeRipsPersistenceWithRepresentativesFromDistanceMatrix": ["computeRipsPersistenceRipserWithRepresentativesFromDistanceMatrix"],
})
REPLACED.update({
    "computeRipsComplexFlat": "continues the removed `computeRipsComplexFlat` (its arrays are the method's result now; Rust flag builder)",
    "computeWeightedAlphaComplexFlat": "continues the removed `computeWeightedAlphaComplexFlat` (its arrays are the method's result now)",
    "computeCechComplexFlat": "continues the removed `computeCechComplexFlat` (merged into `computeCechComplex`)",
    "computeKFoldCoverComplexFlat": "continues the removed `computeKFoldCoverComplexFlat` (merged into `computeKFoldCoverComplex`)",
    "computeRipsPersistenceRipserWithRepresentatives": "replaces `computeRipsPersistenceRipserWithRepresentatives` (vendored Ripser); Rust core, cycles",
    "computeRipsPersistenceRipserWithRepresentativesFromDistanceMatrix":
        "replaces `computeRipsPersistenceRipserWithRepresentativesFromDistanceMatrix` (vendored Ripser); Rust core, cycles",
})


def is_routed(public):
    """A results file recorded on the engine-routing API or later (0.2 builds: `computeRipsPersistence` present)."""
    return "computeRipsPersistence" in set((public or {}).get("classMethods", []))


def is_flat(public):
    """The typed-array API (feat/flat-api and the integration): Rips persistence present, computePersistenceFlat gone."""
    have = set((public or {}).get("classMethods", []))
    return "computeRipsPersistence" in have and "computePersistenceFlat" not in have


# Same name, different call or engine on the integrated typed-array API than on the engine-routing build
# (feat/flat-api, feat/delaunay-cech, feat/witness-voc, feat/rust-representatives, merged).
FLAT_NOTES = {
    "computeRipsComplex": "typed arrays out, Rust flag builder (no simplex tree); was objects",
    "computeRipsComplexFromDistanceMatrix": "typed arrays out, Rust flag builder; was objects",
    "computeWeightedAlphaComplex": "typed arrays out (the removed Flat twin's); was objects",
    "computeKFoldCoverComplex": "typed arrays out; was objects",
    "computeCechComplex": "typed arrays out (its Flat twin merged); was objects; one radius per shared ball (feat/delaunay-cech)",
    "computeEuclideanWitnessComplex": "typed arrays out, kd-tree nearest landmarks and hash tables (feat/witness-voc); was objects",
    "computePersistence": "a typed-array complex in (closed, monotone; Rust validation and order); was a Simplex[] read by GUDHI's tree",
    "computeBettiNumbers": "a typed-array complex in, one persistence computation; was a Simplex[]",
    "computeBettiCurve": "a typed-array complex in, one persistence computation and binary search; was a Simplex[]",
    "computeCubicalComplex": "the Rust core's cells as typed arrays; was GUDHI's bitmap, objects",
    "computeCubicalComplex2D": "the Rust core's cells as typed arrays; was GUDHI's bitmap, objects",
    "computeCubicalComplex3D": "the Rust core's cells as typed arrays; was GUDHI's bitmap, objects",
    "computeCubicalPersistence": "returns the Float64Array (was a persistence object)",
    "computeCubicalPersistence2D": "returns the Float64Array (was a persistence object)",
    "computeCubicalPersistenceFromVertices2D": "returns the Float64Array (was a persistence object)",
    "computeRipsPersistence": "returns the Float64Array; H1 collapse budget by the data's shape (feat/rust-representatives f0031241)",
    "computeRipsPersistenceFromDistanceMatrix": "returns the Float64Array; H1 collapse budget by the data's shape",
    "computeRipsPipeline": "the Rust flag complex fed to the reducer, no simplex tree; returns { pairs, complex, extras }",
    "buildRipsComplexHandle": "holds the Rust flag complex (no simplex tree)",
    "computeWeightedAlphaPipeline": "returns { pairs, complex, extras } (was { complex, extras, persistence })",
    "computeKFoldCoverPipeline": "returns { pairs, complex, extras } (was { complex, extras, persistence })",
    "computeCechPipeline": "computes on the Delaunay-Cech complex for points in dimension 1 to 3 (feat/delaunay-cech)",
    "buildCechComplexHandle": "holds the Delaunay-Cech complex (feat/delaunay-cech): the same complex as GUDHI's, counted like-for-like now",
    "computeVolumeOptimalCyclesMergeTree": "typed arrays in and out, hash-table merge tree (feat/witness-voc); the alpha complex goes in as it comes",
    "computeVolumeOptimalCycle": "typed arrays in and out, hash-table merge tree (feat/witness-voc); the alpha complex goes in as it comes",
}

# Same name, different engine behind it on the engine-routing build (commits aa306c4e, e28c1b30, b42a6348).
ENGINE_NOTES = {
    "computeRipsPersistence": "Rust core",
    "computeCubicalPersistence": "now the Rust core (was GUDHI's bitmap)",
    "computeCubicalPersistence2D": "now the Rust core (was GUDHI's bitmap)",
    "computeCubicalPersistenceFromVertices2D": "now the Rust core (was a C++ union-find)",
    "computeBottleneckDistance": "now the Rust core (k-d tree; was an O(n^2.5 log n) C++ search)",
    "computeBottleneckDistanceForDimension": "now the Rust core (k-d tree)",
    "computeWassersteinDistance": "now exact (Rust network simplex; was Hera at 1%), so the like-for-like check is 1e-12 against POT",
    "computeWassersteinDistanceForDimension": "now exact (Rust network simplex; was Hera at 1%)",
    "computePersistence": "now the twist reducer (was GUDHI's Persistent_cohomology)",
    "computePersistenceFlat": "now the twist reducer",
    "computeBettiNumbers": "now the twist reducer",
    "computeBettiCurve": "now the twist reducer",
    "computeRipsPipeline": "persistence now by the twist reducer (cohomology for flag skeletons)",
    "computeCechPipeline": "persistence now by the twist reducer",
    "computeKFoldCoverPipeline": "persistence now by the twist reducer",
}


def pretty(iid):
    """`name` or `name` (variant) for an implementation id such as computeRipsPersistence:typed."""
    name, _, variant = iid.partition(":")
    return f"`{name}`" + (f" ({variant})" if variant else "")


TOL_NAMES = {"hera": "both within Hera's 1% of POT's exact value", "within1pc": "Hera within 1% of ours",
             "f64": "1e-12", "f32": "1e-6 (float32)", "tight": "Hera within 1e-6 of ours", "exact": "exact",
             "gap": "gap to the exact value", "grid": "half a grid step", "approx": "convention"}


def fmt_ms(x):
    if x is None:
        return "-"
    if x < 1:
        return f"{x:.3f}"
    if x < 10:
        return f"{x:.2f}"
    if x < 100:
        return f"{x:.1f}"
    return f"{x:,.0f}"


def fmt_ratio(r):
    if r is None:
        return "-"
    return f"{r:.2f}" if r < 100 else f"{r:,.0f}"


def gen_api_groups(dist):
    """The groups of the package root in scripts/gen-api-reference.mjs of the
    measured tree (else this tree), and the file's path relative to its tree
    (no local directory)."""
    dist = pathlib.Path(dist)
    if not dist.is_absolute():  # recorded relative to the checkout (run_bench.portable)
        dist = HERE.parents[1] / dist
    for root in (dist.resolve().parent, HERE.parents[1]):
        f = root / "scripts" / "gen-api-reference.mjs"
        if f.exists():
            src = f.read_text()
            # ENTRY_POINTS: the first entry point is the package root; its groups end where the next begins
            start = src.find("specifier: '@topolab/tda-wasm'")
            if start < 0:
                continue
            stop = src.find("specifier:", start + 1)
            body = src[start:stop if stop > 0 else len(src)]
            out = []
            for m in re.finditer(r"title:\s*'([^']+)'.*?functions:\s*\[(.*?)\]", body, re.S):
                out.append((m.group(1), re.findall(r"'([A-Za-z0-9_]+)'", m.group(2))))
            return out, str(f.relative_to(root))
    return [], None


def short_agreement(p, cmp):
    d = p.get("detail") or ""
    agree = p.get("agree")
    if d.startswith("no result"):
        return "no result (see Losses and failures)"
    tag = {True: "same", False: "DIFFERS", None: "n/c"}[agree]
    if agree is None and "different complexes" in d:
        m = re.search(r"([\d,]+) simplices per dim .*? vs ([\d,]+) per dim", d)
        return f"different complex: {m.group(1)} vs {m.group(2)} simplices" if m else "different complex"
    if agree is None and "greedy" in d:
        m = re.search(r"greedy is ([+-][\d.]+%)", d)
        return f"greedy {m.group(1)} vs exact" if m else d
    if agree is None:
        m = re.search(r"max deviation ([\d.]+%)", d)
        return f"convention differs: {m.group(1)} of max" if m else d[:80]
    if cmp == "diagram" or (cmp == "complex+diagram"):
        counts = re.findall(r"H(\d+) (\d+)\+(\d+)", d)
        cnt = ", ".join(f"H{a} {int(b) + int(c):,}" for a, b, c in counts if int(b) + int(c))
        dev = re.findall(r"max pair deviation ([^ ;]+)", d)
        cx = re.search(r"complex: ([\d,]+) simplices", d)
        cxdev = re.search(r"max rel\. value deviation ([^ ,;]+)(, ([\d,]+) values over)?", d)
        s = f"{tag}: "
        if cx:
            s += f"{cx.group(1)} simplices (rel. dev {cxdev.group(1)}" + (f", {cxdev.group(3)} over 1e-12" if cxdev and cxdev.group(3) else "") + "); "
        s += f"{cnt}" + (f"; dev {dev[-1]}" if dev else "")
        if agree is False and "vs" in d:
            s += " - " + "; ".join(x for x in d.split(", ") if " vs " in x)[:160]
        return s
    if cmp == "complex":
        m = re.search(r"([\d,]+) simplices", d)
        dev = re.search(r"max rel\. value deviation ([^ ,;]+)(, ([\d,]+) values over)?", d)
        if m and dev:
            return f"{tag}: {m.group(1)} cells, rel. dev {dev.group(1)}" + (f", {dev.group(3)} over 1e-12" if dev.group(3) else "")
        return f"{tag}: {d[:120]}"
    if cmp == "scalar":
        m = re.search(r"rel\. dev\. ([0-9.e+-]+)", d)
        if m:
            b = re.search(r"bound (1e-\d+)", d)
            return f"{tag} (rel. dev {m.group(1)}" + (f", bound {b.group(1)}" if b else "") + ")"
        m = re.findall(r"\(([+-][\d.e+-]+) vs exact\)|Python [\d.]+ \(([+-][\d.e+-]+)\)", d)
        m2 = re.search(r"ours [\d.]+ \(([+-][\d.e+-]+) vs exact\), Python [\d.]+ \(([+-][\d.e+-]+)\)", d)
        if m2:
            return f"{tag}: vs exact ours {m2.group(1)}, Python {m2.group(2)} (bound 1e-2)"
        return f"{tag}: {d[:100]}"
    if cmp == "array":
        m = re.search(r"max deviation ([^ ]+)", d)
        if m and "half a grid step" in d:
            return f"{tag} within half a grid step (max dev {m.group(1)})"
        return f"{tag} (max dev {m.group(1)})" if m else f"{tag}: {d[:100]}"
    if cmp == "ints":
        return f"{tag}: {d.split(' vs ')[0]}"
    if cmp == "bars":
        m = re.search(r"bars per dim (\[[^\]]*\])", d)
        return f"{tag}: bars per dim {m.group(1)}" if m else f"{tag}: {d[:100]}"
    if cmp == "kfold":
        m = re.search(r"([\d,]+) order-k mosaic vertices identical", d)
        r = re.search(r"radii max rel\. deviation ([^ ;,(]+)( \((\d+) of ([\d,]+) over 1e-12\))?", d)
        s = f"{tag}: {m.group(1)} mosaic vertices" if m else f"{tag}: {d[:80]}"
        if r:
            s += f", radii rel. dev {r.group(1)}" + (f" ({r.group(3)} of {r.group(4)} over 1e-12)" if r.group(3) else "")
        return s
    if cmp == "voc":
        m = re.search(r"([\d,]+) vs ([\d,]+) cycles; ([\d,]+) pairs matched, ([\d,]+) identical volumes, ([\d,]+) identical boundaries", d)
        if m:
            return (f"{tag}: {m.group(1)} cycles" if agree else
                    f"{tag}: {m.group(1)} vs {m.group(2)} cycles, {m.group(4)} same volumes")
    return f"{tag}: {d[:100]}"


def investigation(gid, ours, py):
    for entry in INVESTIGATIONS:
        for (g, o, p) in entry["match"]:
            if gid.startswith(g) and ours.startswith(o) and py.startswith(p):
                return entry
    return None


def git_info(state, path=None):
    """Render a git_state dict recorded by run_bench.py (falls back to reading `path` now)."""
    if state and "commit" in state:
        return (f"`{state['branch']}` at {state['commit'][:8]} {state['subject']}"
                + (" (with uncommitted changes)" if state.get("dirty") else ""))
    if path is None:
        return "unknown"
    try:
        root = subprocess.run(["git", "-C", str(path), "rev-parse", "--show-toplevel"], capture_output=True, text=True).stdout.strip()
        head = subprocess.run(["git", "-C", root, "log", "-1", "--format=%h %s"], capture_output=True, text=True).stdout.strip()
        branch = subprocess.run(["git", "-C", root, "rev-parse", "--abbrev-ref", "HEAD"], capture_output=True, text=True).stdout.strip()
        dirty = subprocess.run(["git", "-C", root, "status", "--porcelain", "--untracked-files=no"], capture_output=True, text=True).stdout.strip()
        return f"`{branch}` at {head}" + (" (with uncommitted changes)" if dirty else "")
    except Exception:
        return "unknown"


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("results")
    ap.add_argument("--out", default=str(HERE / "RESULTS.md"))
    ap.add_argument("--previous", help="an earlier results JSON to mark changes against")
    args = ap.parse_args()
    R = json.loads(pathlib.Path(args.results).read_text())
    meta = R["meta"]
    groups = {g["id"]: g for g in R["groups"]}
    build_plan = cases.plan(R["public"])
    plan = {g["id"]: g for g in build_plan}

    # rows: (our function, python impl) -> {size: (group, pair, impl records)}
    rows = collections.OrderedDict()
    for g in build_plan:
        rec = groups.get(g["id"])
        if not rec:
            continue
        for p, pp in zip(rec["pairs"], g["pairs"]):
            key = (p["ours"], p["py"], g["id"].split(".")[0])
            rows.setdefault(key, {})[g["size"]] = (g, p, pp, rec)

    # ---- the previous run, if given: (our id, python id) -> {size: (ratio_median, pair plan, record pair)}
    prev, prev_meta = {}, None
    if args.previous:
        P_ = json.loads(pathlib.Path(args.previous).read_text())
        prev_meta = P_["meta"]
        prev_groups = {g["id"]: g for g in P_["groups"]}
        for g in cases.plan(P_["public"]):
            rec = prev_groups.get(g["id"])
            if not rec:
                continue
            # Match the recorded pairs to the plan by (ours, python) rather than by
            # position: today's cases.py may add rows the earlier run did not make
            # (the integrated run's `:typed` rows apply to the earlier build too).
            plan_pairs = {(pp["ours"], pp["py"]): pp for pp in g["pairs"]}
            for p in rec["pairs"]:
                pp = plan_pairs.get((p["ours"], p["py"]))
                if pp is None:
                    continue
                prev.setdefault((p["ours"], p["py"], g["id"].split(".")[0]), {})[g["size"]] = (p.get("ratio_median"), pp, p)
    routed_now = is_routed(R["public"])

    def previous_cell(o, pyid, fam, sizes):
        """Earlier ratios for this row, and CHANGED / NEW when the comparison itself changed."""
        if not args.previous:
            return ""
        cands = [o] + PREDECESSORS.get(o, [])
        hit = next((c for c in cands if (c, pyid, fam) in prev), None)
        if hit is None:
            why = REPLACED.get(PREDECESSORS.get(o, [None])[0], "") if o in PREDECESSORS else ""
            return "NEW" + (f": {why}" if why else ": no such comparison in the earlier run")
        old = prev[(hit, pyid, fam)]
        parts = []
        for size in SIZE_ORDER:
            if size in old and old[size][0] is not None:
                parts.append(f"{size} {fmt_ratio(old[size][0])}")
        reasons = []
        if hit != o:
            reasons.append(REPLACED.get(hit, f"continues `{hit}`"))
        base = o.split(":")[0]
        if routed_now and not is_routed(P_["public"]) and base in ENGINE_NOTES and hit == o:
            reasons.append(ENGINE_NOTES[base])
        if is_flat(R["public"]) and not is_flat(P_["public"]) and base in FLAT_NOTES and hit == o:
            reasons.append(FLAT_NOTES[base])
        any_size = next(iter(sizes.values()))
        pp_now = any_size[2]
        pp_old = next(iter(old.values()))[1]
        if (pp_now["cmp"], pp_now["tol"]) != (pp_old["cmp"], pp_old["tol"]) and hit == o:
            reasons.append(f"check changed: {TOL_NAMES.get(pp_old['tol'], pp_old['tol'])} -> "
                           f"{TOL_NAMES.get(pp_now['tol'], pp_now['tol'])}")
        moved = []
        for size, (g, p, pp, rec) in sizes.items():
            r_now = p.get("ratio_median")
            r_old = old.get(size, (None,))[0]
            if r_now and r_old:
                k = r_now / r_old
                if k >= 1.25 or k <= 0.8:
                    moved.append(f"{size} x{k:.2f}")
        cell = " / ".join(parts) or "-"
        if reasons:
            cell = "**CHANGED**: " + "; ".join(reasons) + ". Was " + cell
        if moved:
            cell += " (ratio moved " + ", ".join(moved) + ")"
        return cell

    api_groups, api_src = gen_api_groups(meta["dist"])
    public = R.get("public", {})
    # 0.3: the package root's functions; results recorded on 0.2 builds list class methods
    cls = public.get("functions", public.get("classMethods", []))
    rust = public.get("rustCore", [])
    ladder = public.get("ladder", [])
    mapper = public.get("mapper", [])
    family_of = {}
    for title, methods in api_groups:
        for m in methods:
            family_of[m] = title
    covered = collections.defaultdict(list)
    for (o, pyid, _fam) in rows:
        covered[o.split(":")[0]].append(pyid)
    for g in build_plan:
        for o in g["ours"]:
            covered.setdefault(o.split(":")[0], covered.get(o.split(":")[0], []))

    def fam(fn):
        base = fn.split(":")[0]
        if base in family_of:
            return family_of[base]
        if base in rust:
            return "Rust core (separate build)"
        return "Other"

    order = [t for t, _ in api_groups] + ["Rust core (separate build)", "Other"]
    pos = {}
    for t, ms in api_groups:
        for i, m in enumerate(ms):
            pos[m] = i
    for i, m in enumerate(rust):
        pos[m] = i

    by_family = collections.OrderedDict((t, []) for t in order)
    for key, sizes in rows.items():
        by_family[fam(key[0])].append((key, sizes))
    for t in by_family:
        by_family[t].sort(key=lambda kv: (pos.get(kv[0][0].split(":")[0], 999), kv[0][0], kv[0][1]))

    # ---- tallies. Like-for-like = a Python call doing the same task on the same
    # input. Not like-for-like (timed for reference, counted apart): the full
    # Cech complex against GUDHI's Delaunay-Cech complex, greedy Wasserstein
    # against Hera, and the k-fold cover against a native C++ CLI.
    def like_for_like(pp):
        return pp.get("same_complex", True) and pp["cmp"] != "kfold" and pp["tol"] != "gap" and pp.get("like", True)

    tally = collections.Counter()
    apart = collections.Counter()
    failures = []  # (group, pair, which side, error)
    per_fn = collections.defaultdict(dict)  # (fn, input family) -> size -> (ours median, fastest Python median, its id)
    disagreements = []
    for key, sizes in rows.items():
        for size, (g, p, pp, rec) in sizes.items():
            r = p.get("ratio_median")
            for side, iid in (("ours", p["ours"]), ("py", p["py"])):
                e = rec["impls"].get(f"{side}:{iid}", {}).get("error")
                if e and (g["id"], side, iid) not in {(x[0]["id"], x[2], x[3]) for x in failures}:
                    failures.append((g, p, side, iid, e))
            if p.get("agree") is False and p.get("ratio_median") is not None:
                disagreements.append((g, p, pp))
            if r is None:
                continue
            if not like_for_like(pp):
                apart["Cech builders vs Delaunay-Cech" if not pp.get("same_complex", True) else
                      "k-fold cover vs rhomboidtiling (native)" if pp["cmp"] == "kfold" else
                      "greedy vs Hera" if pp["tol"] == "gap" else "exact Wasserstein vs Hera at 1%"] += 1
                continue
            tally["faster" if r >= FASTER else "slower" if r <= SLOWER else "tie"] += 1
            ours_med = rec["impls"][f"ours:{p['ours']}"]["stats"]["median"]
            py_med = rec["impls"][f"py:{p['py']}"]["stats"]["median"]
            cur = per_fn[(key[0], key[2])].get(size)
            if cur is None or py_med < cur[1]:
                per_fn[(key[0], key[2])][size] = (ours_med, py_med, p["py"])
    gaps = []  # like-for-like (ratio, our fn, python id, size)
    for key, sizes in rows.items():
        for size, (g, p, pp, rec) in sizes.items():
            if p.get("ratio_median") is not None and like_for_like(pp):
                gaps.append((p["ratio_median"], p["ours"], p["py"], size, g["short"]))
    fn_class = collections.defaultdict(list)
    for fn, sz in per_fn.items():
        rs = [v[1] / v[0] for v in sz.values()]
        if all(r >= FASTER for r in rs):
            fn_class["faster"].append(fn)
        elif all(r <= SLOWER for r in rs):
            fn_class["slower"].append(fn)
        else:
            fn_class["mixed"].append(fn)

    pyw, nw = meta["python_worker"], meta["node_worker"]
    loads = [x for g in R["groups"] for x in (g.get("load_before", [None])[0], g.get("load_after", [None])[0]) if x is not None]
    L = []
    w = L.append
    w("# tda-wasm against its Python counterparts, function by function")
    w("")
    w(f"Generated by `report.py` from `results/{pathlib.Path(args.results).name}` (run `{meta['label']}`, "
      f"{meta['started']} to {meta.get('finished', '?')}). Inputs, protocol and how to re-run: [README.md](README.md).")
    w("")
    w("## Run")
    w("")
    w(f"- Machine: {meta['system']['cpu']}, {meta['system']['ncpu']} logical CPUs, {meta['system']['platform']}.")
    w(f"- Load average (1 min) while the groups ran: {min(loads):.1f} to {max(loads):.1f}, median {statistics.median(loads):.1f}. "
      "Other jobs and agents were running; every implementation is single-threaded and the rounds alternate, so a load "
      "spike lands on both sides. Each group's load before and after is in the JSON.")
    w(f"- Ours: Node {nw['node']} (V8 {nw['v8']}), flags `{' '.join(nw['execArgv'])}`. "
      f"Build `{meta['dist']}`: {git_info(meta.get('dist_git'), meta['dist'])}; "
      f"`{'load' if 'version' in nw else 'initialize'}()` took {fmt_ms(nw.get('initMs'))} ms. "
      f"wasm sha256: " + ", ".join(f"`{k}` {v[:12]}" for k, v in meta.get("dist_files", {}).items()) + ".")
    if meta.get("rust_core"):
        w(f"- Rust core: `{meta['rust_core']}`: {git_info(meta.get('rust_core_git'), pathlib.Path(meta['rust_core']).parent)}; version "
          f"{nw.get('rustCoreVersion')}; `initRustCore()` took {fmt_ms(nw.get('rustCoreInitMs'))} ms; wasm sha256 "
          + ", ".join(f"`{k}` {v[:12]}" for k, v in meta.get("rust_core_files", {}).items()) + ".")
    vers = pyw["versions"]
    w(f"- Python {vers['python']} (`{pyw['executable']}`), single-threaded "
      f"({', '.join(f'{k}={v}' for k, v in pyw['threads_env'].items())}).")
    # Thread check: median CPU/wall per implementation over its measured runs.
    cw = {"py": [], "ours": []}
    for g in R["groups"]:
        for k, v in g["impls"].items():
            if v.get("cpu_ms") and v.get("stats") and v["stats"]["median"] >= 50:
                r = statistics.median(c / t for c, t in zip(v["cpu_ms"], v["runs_ms"]) if t > 0)
                cw[k.split(":")[0]].append((r, k.split(":", 1)[1], plan.get(g["id"], {}).get("short", g["id"])))
    if cw["py"]:
        py_over = sorted((x for x in cw["py"] if x[0] > 1.05), reverse=True)
        our_over = sorted((x for x in cw["ours"] if x[0] > 1.1), reverse=True)
        w("- Thread check (median CPU time / wall time of each timed call with a median of 50 ms or more; 1.0 = one "
          f"busy thread): {len(cw['py']) - len(py_over)} of {len(cw['py'])} Python implementations stay at or below "
          "1.05" + (": the exceptions are " + "; ".join(f"{i} on {short} ({r:.2f})" for r, i, short in py_over)
                    + ". CubicalRipser's binaries (`_cripser.abi3.so`, `tcripser.abi3.so`) start a `std::thread` "
                      "internally, which the thread variables do not reach, so those rows are not strictly "
                      "single-threaded" if py_over else "")
          + f". Ours exceeds 1.1 on {len(our_over)} of {len(cw['ours'])}, all object-API calls that create or read many "
          "JS objects or large plain arrays "
          + (f"(up to {our_over[0][0]:.2f}, {our_over[0][1]} on {our_over[0][2]})" if our_over else "")
          + ": V8's garbage collector runs helper threads; the wasm code itself is single-threaded.")
    lic = pyw.get("licences", {})
    w("- Python libraries: " + "; ".join(
        f"{k} {v}" + (f" ({lic[k]})" if lic.get(k) else "") for k, v in vers.items() if k != "python" and v) + ".")
    prov = None
    for g in R["groups"]:
        for k, v in g["impls"].items():
            if k == "py:rhomboid.fslices" and v.get("summary"):
                prov = v["summary"].get("provenance")
    if prov:
        w(f"- Native reference for the k-fold cover: `geoo89/rhomboidtiling` at {str(prov.get('commit', ''))[:12]}, CGAL "
          f"{prov.get('cgal')}, {prov.get('compiler')}, patches: {', '.join(prov.get('patches', []))} (MIT; built from "
          "`scripts/prepare_rhomboid_oracle.py`).")
    pr = meta["protocol"]
    w(f"- Protocol: same input files and parameters on both sides; only the library call and the object it returns "
      f"are timed; warmup once (twice under {pr['warm_twice_below_ms']} ms); {pr['runs']} measured runs "
      f"({pr['few_runs']} when a warmup took over {pr['few_runs_above_ms'] / 1000:.0f} s); within a round all "
      "implementations of a group run in turn and the order reverses every round; a full garbage collection before "
      "every timed call, outside the timer; agreement checked on the last run's output, outside the timer.")
    w("")
    w("## Summary")
    w("")
    n_cmp = sum(tally.values())
    w(f"- {n_cmp} like-for-like timed comparisons (function x Python counterpart x size): ours faster "
      f"(Python median / ours median >= {FASTER}) in **{tally['faster']}**, slower (<= {SLOWER:.2f}) in "
      f"**{tally['slower']}**, within 10% in **{tally['tie']}**. Timed for reference but not counted: "
      + ", ".join(f"{k} ({v})" for k, v in apart.items()) + ".")
    fam_count = collections.Counter(f for f, _ in per_fn)
    label_fn = lambda f, fm: pretty(f) + (f" [{fm}]" if fam_count[f] > 1 else "")
    fastest = lambda fns: ", ".join(label_fn(f, fm) for f, fm in sorted(fns)) or "none"
    w(f"- Against the fastest like-for-like Python counterpart at each size: ours faster at every measured size for "
      f"{len(fn_class['faster'])} functions ({fastest(fn_class['faster'])}); slower at every measured size for "
      f"{len(fn_class['slower'])} ({fastest(fn_class['slower'])}); mixed for {len(fn_class['mixed'])} "
      f"({fastest(fn_class['mixed'])}).")
    gaps.sort()
    fmt_gap = lambda r, o, py, size, short: f"{pretty(o)} vs {py} at {size} ({short}): x{fmt_ratio(r)}"
    w("- Largest gaps (median ratio): ours slowest against " + "; ".join(fmt_gap(*x) for x in gaps[:6])
      + ". Ours fastest against " + "; ".join(fmt_gap(*x) for x in gaps[::-1][:6]) + ".")
    if failures:
        w(f"- Failed calls: {len(failures)}, listed under Losses and failures.")
    w(f"- Disagreements: {len(disagreements)} (function x counterpart x size), each investigated below.")
    nc = [f for f in cls + rust if f in cases.NO_COUNTERPART]
    notcov = [f for f in cls + rust if f not in covered and f not in cases.NO_COUNTERPART]
    w(f"- No Python counterpart: {len(nc)} public functions (listed below). Not covered by this harness: "
      f"{len(notcov)}" + (f" - **{', '.join(notcov)}**" if notcov else "") + ".")
    w("")
    w("## Losses and failures")
    w("")
    losses = sorted((x for x in gaps if x[0] <= SLOWER), key=lambda x: x[0])
    w(f"Every like-for-like comparison in which ours is slower (Python median / ours median <= {SLOWER:.2f}), "
      f"slowest first ({len(losses)}):")
    w("")
    for r, o, py, size, short in losses:
        rec = groups[[g for g in build_plan if g["size"] == size and any(pp["ours"] == o and pp["py"] == py for pp in g["pairs"])][0]["id"]]
        om, pm = rec["impls"][f"ours:{o}"]["stats"]["median"], rec["impls"][f"py:{py}"]["stats"]["median"]
        w(f"- {pretty(o)} vs {py}, {size} ({short}): x{fmt_ratio(r)} ({fmt_ms(om)} ms against {fmt_ms(pm)} ms)")
    if failures:
        w("")
        w("Calls that did not return a result:")
        w("")
        for g, p, side, iid, e in failures:
            w(f"- {'ours' if side == 'ours' else 'Python'} {pretty(iid) if side == 'ours' else iid}, {g['size']} "
              f"({g['short']}): {e.splitlines()[0][:300]}")
    w("")
    w("## Results")
    w("")
    w("Times are wall-clock milliseconds, `min / median`. **ratio** = Python median / ours median, then Python min / "
      "ours min in parentheses: above 1 ours is faster. S is the Explorer-sized input, L the large one. "
      "**agreement** compares the outputs of the last measured run (`same` within the stated tolerance; `n/c` = not "
      "comparable by design, see the note; `DIFFERS` = see Disagreements).")
    w("")
    if args.previous:
        w(f"**previous run** gives the median ratios of run `{prev_meta['label']}` "
          f"({git_info(prev_meta.get('dist_git'), prev_meta['dist'])}) for the same comparison; **CHANGED** marks a "
          "row whose comparison is not the same as before (a renamed or replaced method, another engine behind the same "
          "name, another check), **NEW** a comparison the earlier run did not make, and *ratio moved* a change of the "
          "median ratio by 25% or more at a size.")
        w("")
        w("| function | Python counterpart | sizes | ours min / median | Python min / median | ratio | agreement | previous run |")
        w("|---|---|---|---:|---:|---:|---|---|")
    else:
        w("| function | Python counterpart | sizes | ours min / median | Python min / median | ratio | agreement |")
        w("|---|---|---|---:|---:|---:|---|")
    notes_seen = collections.OrderedDict()
    for t, items in by_family.items():
        if not items:
            continue
        w(f"| **{t}** | | | | | | |" + (" |" if args.previous else ""))
        for (o, pyid, fam_id), sizes in items:
            cells = {k: [] for k in ("sizes", "ours", "py", "ratio", "agree")}
            note_ids = []
            for size in sorted(sizes, key=lambda z: SIZE_ORDER.index(z) if z in SIZE_ORDER else 99):
                g, p, pp, rec = sizes[size]
                ro, rp = rec["impls"][f"ours:{o}"], rec["impls"][f"py:{pyid}"]
                so, sp = ro.get("stats") or {}, rp.get("stats") or {}
                cells["sizes"].append(f"{size}: {g['short']}")
                cells["ours"].append(f"{fmt_ms(so.get('min'))} / {fmt_ms(so.get('median'))}" if so else
                                     f"failed: {(ro.get('error') or '')[:60]}")
                cells["py"].append(f"{fmt_ms(sp.get('min'))} / {fmt_ms(sp.get('median'))}" if sp else
                                   f"failed: {(rp.get('error') or '')[:60]}")
                cells["ratio"].append(f"{fmt_ratio(p.get('ratio_median'))} ({fmt_ratio(p.get('ratio_min'))})"
                                      if p.get("ratio_median") else "-")
                cells["agree"].append(short_agreement(p, pp["cmp"]))
                if pp.get("note"):
                    nid = notes_seen.setdefault(pp["note"], len(notes_seen) + 1)
                    if nid not in note_ids:
                        note_ids.append(nid)
            fn = pretty(o)
            pyc = cases.PY.get(pyid, pyid) + "".join(f" [{n}]" for n in note_ids)
            j = lambda k: "<br>".join(x.replace("|", "\\|") for x in cells[k])
            extra = f" {previous_cell(o, pyid, fam_id, sizes)} |" if args.previous else ""
            w(f"| {fn} | {pyc} | {j('sizes')} | {j('ours')} | {j('py')} | {j('ratio')} | {j('agree')} |{extra}")
    w("")
    w("Notes:")
    w("")
    for text, nid in notes_seen.items():
        w(f"{nid}. {text}.")
    w("")
    w("## Disagreements, investigated")
    w("")
    if not disagreements:
        w("None.")
    causes = collections.OrderedDict((id(e), (e, [])) for e in INVESTIGATIONS)
    for g, p, pp in disagreements:
        entry = investigation(g["id"], p["ours"], p["py"])
        key = id(entry) if entry else ("open", g["id"], p["ours"], p["py"])
        causes.setdefault(key, (entry, []))[1].append((g, p))
    for entry, hits in causes.values():
        if not hits:
            continue
        w(f"### {entry['title'] if entry else 'NOT YET INVESTIGATED: ' + hits[0][1]['ours'] + ' vs ' + hits[0][1]['py']}")
        w("")
        merged = collections.OrderedDict()  # rows with the same size and the same detail share one line
        for g, p in hits:
            merged.setdefault((g["size"], g["short"], p["detail"]), []).append(f"`{p['ours']}` vs {p['py']}")
        for (size, short, detail), names in merged.items():
            w(f"- {', '.join(names)}, {size} ({short}): {detail}.")
        w("")
        w(entry["text"] if entry else "**Not investigated yet.**")
        w("")
    w("## Functions with no Python counterpart")
    w("")
    by_reason = collections.OrderedDict()
    for f in cls + rust:
        if f in cases.NO_COUNTERPART:
            by_reason.setdefault(cases.NO_COUNTERPART[f], []).append(f)
    for reason, fns in by_reason.items():
        w(f"- {', '.join(f'`{f}`' for f in fns)}: {reason}.")
    w("")
    w("## Coverage")
    w("")
    what = ("Functions of `@topolab/tda-wasm` in the measured build: {n} (read from `dist/index.d.ts`"
            if "functions" in public else
            "Class methods of `GudhiPersistentCohomology` in the measured build: {n} public (read from `persistent_cohomology.d.ts`")
    w(f"- {what.format(n=len(cls))}; grouped as in `{api_src or 'scripts/gen-api-reference.mjs'}`). "
      f"Timed against a counterpart: {sum(1 for f in cls if covered.get(f))}; no counterpart: "
      f"{sum(1 for f in cls if f in cases.NO_COUNTERPART)}; not covered: {sum(1 for f in cls if f not in covered and f not in cases.NO_COUNTERPART)}.")
    if rust:
        w(f"- Rust core exports: {len(rust)} ({', '.join(f'`{f}`' for f in rust)}); timed: "
          f"{', '.join(f'`{f}`' for f in rust if covered.get(f))}.")
    if ladder:
        where = f"`{meta['ladder']}`" if meta.get("ladder") else "`@topolab/tda-wasm/ladder`"
        w(f"- Ladder engine ({where}), listed only (timed by `benchmarks/benchmark_ladder.mjs`): "
          + ", ".join(f"`{f}`" for f in ladder) + ".")
    if mapper:
        w("- Mapper (`@topolab/tda-wasm/mapper`, pure TypeScript), listed only (not timed by this harness): "
          + ", ".join(f"`{f}`" for f in mapper) + ".")
    if notcov:
        w(f"- **NOT COVERED** (public in this build, but neither timed nor listed as having no counterpart): "
          + ", ".join(f"`{f}`" for f in notcov) + ". Add them to `adapter.mjs` and `cases.py`.")
    w("")
    extra = []
    for g in R["groups"]:
        for k, v in g["impls"].items():
            if k.startswith("ours:") and ":" in k[5:] and v.get("stats") and k.endswith("complexIn"):
                extra.append((k[5:], plan.get(g["id"], {}).get("short", g["label"]), v["stats"]))
    if extra:
        w("## Supplementary: ours with the input complex given")
        w("")
        w("The volume-optimal-cycle rows above time points in, cycles out (the alpha complex plus the "
          "volume-optimal-cycle call), because HomCloud's PH-tree path only takes points. The volume-optimal-cycle "
          "call alone, on an alpha complex built outside the timer:")
        w("")
        for k, short, st in extra:
            w(f"- {pretty(k)}, {short}: {fmt_ms(st['min'])} / {fmt_ms(st['median'])} ms.")
        w("")
    pathlib.Path(args.out).write_text("\n".join(L) + "\n")
    print(f"wrote {args.out}: {len(rows)} rows, {n_cmp} comparisons, {len(disagreements)} disagreements")


if __name__ == "__main__":
    main()
