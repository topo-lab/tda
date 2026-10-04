#!/usr/bin/env python3
"""Render RESULTS.md from a results/<label>.json written by run_bench.py.

    python report.py results/<label>.json [--out RESULTS.md]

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

# ---------------------------------------------------------------------------
# hand-written: what investigating each disagreement found. An entry covers the
# rows matched by any of its (group-id prefix, our impl id prefix, Python impl
# id prefix) patterns ("" matches everything). Rows that disagree and match no
# entry are printed as NOT YET INVESTIGATED.
# ---------------------------------------------------------------------------
INVESTIGATIONS = [
    {
        "match": [("alpha.L", "computeWeightedAlphaPipeline", "gudhi.alpha.safe"),
                  ("alpha.L", "computeAlphaComplexPersistence", "gudhi.alpha.safe")],
        "title": "Alpha diagram at 100,000 points against GUDHI 'safe': GUDHI 'safe' is the one that is off",
        "text": (
            "`python investigate.py alpha tmp/<label>/alpha.L 100000` compares each diagram with GUDHI's "
            "`precision='exact'` diagram (Z/2, `persistence_dim_max=True`). Ours agrees with it to 9.3e-18 and GUDHI "
            "'fast' to 6.5e-16, with the same counts in every dimension. GUDHI 'safe' does not: its pairs are up to "
            "3.05e-13 from the exact ones, and of the 172,723 finite H2 pairs that all four diagrams have, the exact "
            "one has 5 shorter than the count threshold (1e-12 of the largest finite value, 1.3e-15) where 'safe' "
            "has 4: its fifth-shortest pair is 1.37e-15 long, the exact one 1.30e-15. So this row flags an "
            "inaccuracy of GUDHI's 'safe' mode on this input (its values are up to 3.6e-9 off exact, see the next "
            "entry), not of ours. The complex half of the `computeAlphaComplexPersistence` row is the value "
            "difference explained in the next entry. (A first version of this check used "
            "`SimplexTree.persistence()`, which recomputes over Z/11 with `persistence_dim_max=False`, and showed a "
            "spurious 3.9e-7 gap on one H1 pair for every implementation; the script now reads "
            "`persistence_intervals_in_dimension` after an explicit Z/2 computation.)")
    },
    {
        "match": [("alpha.", "computeWeightedAlphaComplex", "gudhi.alpha."),
                  ("alpha.", "buildWeightedAlphaComplexHandle", "gudhi.alpha."),
                  ("alpha.", "computeAlphaComplexPersistence", "gudhi.alpha.")],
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
    """GROUPS of scripts/gen-api-reference.mjs in the measured tree (else this tree)."""
    for root in (pathlib.Path(dist).resolve().parent, HERE.parents[1]):
        f = root / "scripts" / "gen-api-reference.mjs"
        if f.exists():
            src = f.read_text()
            body = src[src.index("const GROUPS"):src.index("];\n", src.index("const GROUPS"))]
            out = []
            for m in re.finditer(r"title:\s*'([^']+)'.*?methods:\s*\[(.*?)\]", body, re.S):
                out.append((m.group(1), re.findall(r"'([A-Za-z0-9_]+)'", m.group(2))))
            return out, str(f)
    return [], None


def short_agreement(p, cmp):
    d = p.get("detail") or ""
    agree = p.get("agree")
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
        m = re.search(r"rel\. dev\. ([^ )]+)", d)
        if m:
            return f"{tag} (rel. dev {m.group(1)})"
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
    args = ap.parse_args()
    R = json.loads(pathlib.Path(args.results).read_text())
    meta = R["meta"]
    groups = {g["id"]: g for g in R["groups"]}
    plan = {g["id"]: g for g in cases.GROUPS}

    # rows: (our function, python impl) -> {size: (group, pair, impl records)}
    rows = collections.OrderedDict()
    for g in cases.GROUPS:
        rec = groups.get(g["id"])
        if not rec:
            continue
        for p, pp in zip(rec["pairs"], g["pairs"]):
            key = (p["ours"], p["py"])
            rows.setdefault(key, {})[g["size"]] = (g, p, pp, rec)

    api_groups, api_src = gen_api_groups(meta["dist"])
    public = R.get("public", {})
    cls = public.get("classMethods", [])
    rust = public.get("rustCore", [])
    ladder = public.get("ladder", [])
    family_of = {}
    for title, methods in api_groups:
        for m in methods:
            family_of[m] = title
    covered = collections.defaultdict(list)
    for (o, pyid) in rows:
        covered[o.split(":")[0]].append(pyid)
    for g in cases.GROUPS:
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
        return pp.get("same_complex", True) and pp["cmp"] != "kfold" and pp["tol"] != "gap"

    tally = collections.Counter()
    apart = collections.Counter()
    per_fn = collections.defaultdict(dict)  # fn -> size -> (ours median, fastest Python median, its id)
    disagreements = []
    for key, sizes in rows.items():
        for size, (g, p, pp, rec) in sizes.items():
            r = p.get("ratio_median")
            if p.get("agree") is False:
                disagreements.append((g, p, pp))
            if r is None:
                continue
            if not like_for_like(pp):
                apart["Cech builders vs Delaunay-Cech" if not pp.get("same_complex", True) else
                      "k-fold cover vs rhomboidtiling (native)" if pp["cmp"] == "kfold" else "greedy vs Hera"] += 1
                continue
            tally["faster" if r >= FASTER else "slower" if r <= SLOWER else "tie"] += 1
            ours_med = rec["impls"][f"ours:{p['ours']}"]["stats"]["median"]
            py_med = rec["impls"][f"py:{p['py']}"]["stats"]["median"]
            cur = per_fn[key[0]].get(size)
            if cur is None or py_med < cur[1]:
                per_fn[key[0]][size] = (ours_med, py_med, p["py"])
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
      f"Build `{meta['dist']}`: {git_info(meta.get('dist_git'), meta['dist'])}; `initialize()` took {fmt_ms(nw.get('initMs'))} ms. "
      f"wasm sha256: " + ", ".join(f"`{k}` {v[:12]}" for k, v in meta.get("dist_files", {}).items()) + ".")
    if meta.get("rust_core"):
        w(f"- Rust core: `{meta['rust_core']}`: {git_info(meta.get('rust_core_git'), pathlib.Path(meta['rust_core']).parent)}; version "
          f"{nw.get('rustCoreVersion')}; `initRustCore()` took {fmt_ms(nw.get('rustCoreInitMs'))} ms; wasm sha256 "
          + ", ".join(f"`{k}` {v[:12]}" for k, v in meta.get("rust_core_files", {}).items()) + ".")
    vers = pyw["versions"]
    w(f"- Python {vers['python']} (`{pyw['executable']}`, a venv over the `AI` conda env), single-threaded "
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
    fastest = lambda fns: ", ".join(f"`{f}`" for f in sorted(fns)) or "none"
    w(f"- Against the fastest like-for-like Python counterpart at each size: ours faster at both sizes for "
      f"{len(fn_class['faster'])} functions ({fastest(fn_class['faster'])}); slower at both sizes for "
      f"{len(fn_class['slower'])} ({fastest(fn_class['slower'])}); mixed for {len(fn_class['mixed'])} "
      f"({fastest(fn_class['mixed'])}).")
    gaps.sort()
    fmt_gap = lambda r, o, py, size, short: f"`{o}` vs {py} at {size} ({short}): x{fmt_ratio(r)}"
    w("- Largest gaps (median ratio): ours slowest against " + "; ".join(fmt_gap(*x) for x in gaps[:6])
      + ". Ours fastest against " + "; ".join(fmt_gap(*x) for x in gaps[::-1][:6]) + ".")
    w(f"- Disagreements: {len(disagreements)} (function x counterpart x size), each investigated below.")
    nc = [f for f in cls + rust if f in cases.NO_COUNTERPART]
    notcov = [f for f in cls + rust if f not in covered and f not in cases.NO_COUNTERPART]
    w(f"- No Python counterpart: {len(nc)} public functions (listed below). Not covered by this harness: "
      f"{len(notcov)}" + (f" - **{', '.join(notcov)}**" if notcov else "") + ".")
    w("")
    w("## Results")
    w("")
    w("Times are wall-clock milliseconds, `min / median`. **ratio** = Python median / ours median, then Python min / "
      "ours min in parentheses: above 1 ours is faster. S is the Explorer-sized input, L the large one. "
      "**agreement** compares the outputs of the last measured run (`same` within the stated tolerance; `n/c` = not "
      "comparable by design, see the note; `DIFFERS` = see Disagreements).")
    w("")
    w("| function | Python counterpart | sizes | ours min / median | Python min / median | ratio | agreement |")
    w("|---|---|---|---:|---:|---:|---|")
    notes_seen = collections.OrderedDict()
    for t, items in by_family.items():
        if not items:
            continue
        w(f"| **{t}** | | | | | | |")
        for (o, pyid), sizes in items:
            cells = {k: [] for k in ("sizes", "ours", "py", "ratio", "agree")}
            note_ids = []
            for size in ("S", "L"):
                if size not in sizes:
                    continue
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
            fn = f"`{o.split(':')[0]}`" + (f" ({o.split(':')[1]})" if ":" in o else "")
            pyc = cases.PY.get(pyid, pyid) + "".join(f" [{n}]" for n in note_ids)
            j = lambda k: "<br>".join(x.replace("|", "\\|") for x in cells[k])
            w(f"| {fn} | {pyc} | {j('sizes')} | {j('ours')} | {j('py')} | {j('ratio')} | {j('agree')} |")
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
    w(f"- Class methods of `GudhiPersistentCohomology` in the measured build: {len(cls)} public "
      f"(read from `persistent_cohomology.d.ts`; grouped as in `{api_src or 'scripts/gen-api-reference.mjs'}`). "
      f"Timed against a counterpart: {sum(1 for f in cls if covered.get(f))}; no counterpart: "
      f"{sum(1 for f in cls if f in cases.NO_COUNTERPART)}; not covered: {sum(1 for f in cls if f not in covered and f not in cases.NO_COUNTERPART)}.")
    if rust:
        w(f"- Rust core exports: {len(rust)} ({', '.join(f'`{f}`' for f in rust)}); timed: "
          f"{', '.join(f'`{f}`' for f in rust if covered.get(f))}.")
    if ladder:
        w(f"- Ladder engine (`{meta.get('ladder')}`), listed only (compared with commutazzio elsewhere): "
          + ", ".join(f"`{f}`" for f in ladder) + ".")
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
        w("The volume-optimal-cycle rows above time points in, cycles out (`computeWeightedAlphaComplex` plus the VOC "
          "call), because HomCloud's PH-tree path only takes points. The VOC call alone, on an alpha complex built "
          "outside the timer:")
        w("")
        for k, short, st in extra:
            w(f"- `{k.split(':')[0]}`, {short}: {fmt_ms(st['min'])} / {fmt_ms(st['median'])} ms.")
        w("")
    pathlib.Path(args.out).write_text("\n".join(L) + "\n")
    print(f"wrote {args.out}: {len(rows)} rows, {n_cmp} comparisons, {len(disagreements)} disagreements")


if __name__ == "__main__":
    main()
