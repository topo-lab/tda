#!/usr/bin/env python3
"""Render SWEEP.md from a size-sweep results JSON (`run_bench.py --plan sweep`).

    python sweep_report.py results/sweep.json [--previous results/<earlier sweep>.json] [--out SWEEP.md]

One table per (our function, input family): a row per size with ours and every
Python counterpart's median time per call and the ratio (Python median / ours
median: above 1 ours is faster), the crossover size where a ratio crosses 1,
and whether the outputs agreed at that size. With --previous, every ratio also
shows the earlier run's ratio at the same size.

Like-for-like is decided as in report.py: the full Cech complex against GUDHI's
Delaunay-Cech complex, the greedy Wasserstein against Hera, exact Wasserstein
against Hera at 1% and the k-fold cover against the native rhomboidtiling CLI
are timed for reference and not counted.
"""
import argparse
import collections
import json
import math
import pathlib
import statistics
import sys

HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import cases  # noqa: E402
from report import (INVESTIGATIONS, fmt_ms, fmt_ratio, gen_api_groups, git_info, pretty,  # noqa: E402
                    short_agreement)

CLOSE = 1.1  # ratios in [1, CLOSE) are listed as close calls


def like_for_like(pp):
    return pp.get("same_complex", True) and pp["cmp"] != "kfold" and pp["tol"] != "gap" and pp.get("like", True)


def reference_kind(pp):
    if not pp.get("same_complex", True):
        return "Cech builders vs Delaunay-Cech"
    if pp["cmp"] == "kfold":
        return "k-fold cover vs rhomboidtiling (native)"
    if pp["tol"] == "gap":
        return "greedy vs Hera"
    return "exact Wasserstein vs Hera at 1%"


def crossovers(points):
    """points: [(x, ratio)] sorted by x. Each sign change of log(ratio) between two sizes,
    with the size where the log-log line between them crosses 1."""
    out = []
    for (x0, r0), (x1, r1) in zip(points, points[1:]):
        if r0 is None or r1 is None or r0 <= 0 or r1 <= 0:
            continue
        if (r0 >= 1) != (r1 >= 1):
            l0, l1 = math.log(r0), math.log(r1)
            t = l0 / (l0 - l1)
            x = math.exp(math.log(x0) + t * (math.log(x1) - math.log(x0)))
            out.append((x0, x1, x, r0 < 1))
    return out


def fmt_x(x):
    return f"{int(x):,}" if float(x).is_integer() else (f"{x:,.0f}" if x >= 10 else f"{x:.1f}")


def fmt_t(ms):
    """A median time per call in ms: 3 significant digits below 1 ms (calls of microseconds)."""
    if ms is None:
        return "-"
    return f"{ms:.3g}" if ms < 1 else fmt_ms(ms)


# What varies along each family's sweep (the per-size input is in the table).
FAMILY_TITLES = {
    "rips_tree": "noisy torus in R^3, points; edge length on the power law through S (200 pts, 0.7) and L (2,000, 0.3); simplices up to dim 3",
    "rips_tree_dm": "the same tori as distance matrices; the same edge lengths",
    "ripser": "noisy torus in R^3, points; complete Rips (no threshold), H0-H1",
    "ripser_dm": "the same tori as distance matrices; complete Rips, H0-H1",
    "rips_thr": "noisy torus in R^3, points; the rips_tree edge lengths; H0-H2",
    "alpha": "uniform points in [0,1]^3 (weights 0)",
    "cech": "noisy torus in R^3; radius on the power law through S (200 pts, 0.35) and L (2,000, 0.15); dim <= 3",
    "witness": "uniform points in [0,1]^3 as witnesses; landmarks and alpha^2 on the power law through S (300 pts: 30, 0.05) and L (10,000: 300, 0.005)",
    "persistence": "Rips complexes of the rips_tree tori, given as input; Betti grid of 100 values per 200 points",
    "landscape": "diagrams of the S/L generator; level 2; grid size on the power law through S (200 pairs, 100) and L (10,000, 1,000)",
    "image": "diagrams of the S/L generator; image side on the power law through S (200 pairs, 20) and L (10,000, 50)",
    "bottleneck": "two diagrams of the S/L generator (half H0, half H1); all pairs / H1 only",
    "wasserstein": "two diagrams of the S/L generator; q = 2, L-infinity ground metric; all pairs / H1 only",
    "cubical_cells_2d": "smooth images (40 Gaussian bumps + noise), all cells",
    "cubical_cells_3d": "smooth volumes (20 Gaussian bumps + noise), all cells",
    "cubical_T2d": "smooth images, T-construction (values on pixels)",
    "cubical_V2d": "smooth images, V-construction (values on vertices)",
    "cubical_T3d": "smooth volumes, T-construction",
    "zigzag": "sliding-window Rips zigzag on a noisy circle; up to S radius 0.3 and a window of a fifth of the points, then the power law through S and L",
    "kfold": "uniform points in [-1,1]^3, k = 3",
    "voc": "uniform points in [0,1]^3, alpha filtration, H2; single pair = the most persistent",
}


def sl_ids():
    """(family, data) -> the S/L group id with the same input, so a sweep point at the S or L
    size finds the investigation notes written for the S/L run."""
    out = {}
    for g in cases.GROUPS_ALL:
        out[(g["id"].split(".")[0], json.dumps(g["data"], sort_keys=True))] = g["id"]
    return out


def investigation(gid, data, ours, py, sl):
    fam = gid.split(".")[0]
    cands = [sl.get((fam, json.dumps(data, sort_keys=True))), gid]
    for entry in INVESTIGATIONS:
        for (g, o, p) in entry["match"]:
            for c in cands:
                if c and c.startswith(g) and ours.startswith(o) and py.startswith(p):
                    return entry
    return None


def load_series(R):
    """(our id, family) -> {"x": {x: (group plan, rec)}, "pairs": {py id: {x: (plan pair, rec pair)}}}."""
    groups = {g["id"]: g for g in R["groups"]}
    series = collections.OrderedDict()
    for g in cases.plan(R["public"], cases.SWEEP_GROUPS):
        rec = groups.get(g["id"])
        if not rec:
            continue
        fam = g["id"].split(".")[0]
        recp = {(p["ours"], p["py"]): p for p in rec["pairs"]}
        for pp in g["pairs"]:
            p = recp.get((pp["ours"], pp["py"]))
            if p is None:
                continue
            s = series.setdefault((pp["ours"], fam), {"x": {}, "pairs": collections.OrderedDict()})
            s["x"][g["x"]] = (g, rec)
            s["pairs"].setdefault(pp["py"], {})[g["x"]] = (pp, p)
    return series


# A sweep recorded on the 0.2 API (class methods; results/sweep.json, sweep-a0addb98.json):
# (family, its implementation id) -> the 0.3 id that continues it with the same counterpart.
# The 0.3 functions take typed arrays, so they continue the `:typed` rows where both forms
# were timed; rows with no 0.3 successor (handles, greedy Wasserstein, the plain-array
# forms) have no entry.
PREVIOUS_02 = {
    ("rips_tree", "computeRipsComplex:typed"): "ripsComplex",
    ("rips_tree", "computeRipsPipeline:withSimplices"): "ripsComplex:persistence",
    ("rips_tree_dm", "computeRipsComplexFromDistanceMatrix:typed"): "ripsComplex:distances",
    ("ripser", "computeRipsPersistence:typed"): "ripsPersistence",
    ("ripser", "computeRipsPersistenceWithRepresentatives"): "ripsPersistence:cycles",
    ("ripser", "computeRipsPersistenceWithRepresentatives:cocycles"): "ripsPersistence:cocycles",
    ("ripser_dm", "computeRipsPersistenceFromDistanceMatrix:typed"): "ripsPersistence:distances",
    ("ripser_dm", "computeRipsPersistenceWithRepresentativesFromDistanceMatrix"): "ripsPersistence:distances,cycles",
    ("ripser_dm", "computeRipsPersistenceWithRepresentativesFromDistanceMatrix:cocycles"): "ripsPersistence:distances,cocycles",
    ("rips_thr", "computeRipsPersistence:typed"): "ripsPersistence",
    ("alpha", "computeWeightedAlphaComplex:typed"): "alphaComplex",
    ("alpha", "computeWeightedAlphaPipeline"): "alphaPersistence",
    ("alpha", "computeWeightedAlphaPipeline:withSimplices"): "alphaPersistence:complex",
    ("cech", "computeCechComplex:typed"): "cechComplex",
    ("cech", "computeCechPipeline"): "cechPersistence",
    ("cech", "computeDelaunayCechComplex:typed"): "delaunayCechComplex",
    ("witness", "computeEuclideanWitnessComplex:typed"): "witnessComplex",
    ("witness", "computeEuclideanWitnessComplex:objects"): "witnessComplex:objects",
    ("persistence", "computePersistence"): "persistence",
    ("persistence", "computeBettiNumbers"): "bettiNumbers",
    ("persistence", "computeBettiCurve"): "bettiCurve",
    ("landscape", "computePersistenceLandscape"): "persistenceLandscape",
    ("image", "computePersistenceImage"): "persistenceImage",
    ("bottleneck", "computeBottleneckDistance"): "diagramBottleneck:merged",
    ("bottleneck", "computeBottleneckDistanceForDimension"): "diagramBottleneck",
    ("wasserstein", "computeWassersteinDistance"): "diagramWasserstein:merged",
    ("wasserstein", "computeWassersteinDistanceForDimension"): "diagramWasserstein",
    ("cubical_cells_2d", "computeCubicalComplex2D:typed"): "cubicalComplex",
    ("cubical_cells_3d", "computeCubicalComplex:typed"): "cubicalComplex",
    ("cubical_T2d", "computeCubicalPersistence2D:typed"): "cubicalPersistence",
    ("cubical_V2d", "computeCubicalPersistenceFromVertices2D:typed"): "cubicalPersistence:V",
    ("cubical_T3d", "computeCubicalPersistence:typed"): "cubicalPersistence",
    ("zigzag", "computeZigzagPersistence"): "zigzagPersistence:index",
    ("zigzag", "computeFilteredZigzagPersistence"): "zigzagPersistence",
    ("kfold", "computeKFoldCoverComplex:typed"): "kFoldCoverComplex",
    ("kfold", "computeKFoldCoverPipeline"): "kFoldCoverPersistence:complex",
    ("voc", "computeVolumeOptimalCyclesMergeTree:typed"): "volumeOptimalCycles",
    ("voc", "computeVolumeOptimalCycle:typed"): "volumeOptimalCycles:pair",
}


def previous_ratios(P_):
    """(our id, py id, family, x) -> ratio of an earlier sweep, under this API's ids."""
    on_02 = "functions" not in (P_.get("public") or {})
    out = {}
    for g in P_["groups"]:
        fam = g["id"].split(".")[0]
        for p in g.get("pairs", []):
            o = PREVIOUS_02.get((fam, p["ours"])) if on_02 else p["ours"]
            if o is not None and g.get("x") is not None:
                out[(o, p["py"], fam, g["x"])] = p.get("ratio_median")
    return out


def group_build(rec, meta):
    """The engine build a group was measured on (run_bench.py records it per group; older files: the run's)."""
    if rec.get("build"):
        return rec["build"]
    c = (meta.get("dist_git") or {}).get("commit") or "unknown"
    return c[:12] + ("+dirty" if (meta.get("dist_git") or {}).get("dirty") else "")


def builds_of(s, meta, py=None):
    """The builds behind one series (in size order, without repeats)."""
    xs = sorted(s["x"]) if py is None else sorted(s["pairs"][py])
    out = []
    for x in xs:
        b = group_build(s["x"][x][1], meta)
        if b not in out:
            out.append(b)
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("results")
    ap.add_argument("--out", default=str(HERE / "SWEEP.md"))
    ap.add_argument("--previous", help="an earlier sweep JSON (the build before): its ratio is shown beside each one")
    args = ap.parse_args()
    R = json.loads(pathlib.Path(args.results).read_text())
    meta = R["meta"]
    series = load_series(R)
    prev, prev_meta = {}, None
    if args.previous:
        P_ = json.loads(pathlib.Path(args.previous).read_text())
        prev_meta = P_["meta"]
        prev = previous_ratios(P_)
    sl = sl_ids()

    api_groups, _ = gen_api_groups(meta["dist"])
    family_of, pos = {}, {}
    for title, methods in api_groups:
        for i, m in enumerate(methods):
            family_of[m] = title
            pos[m] = i
    order = [t for t, _ in api_groups] + ["Other"]

    # ---- tallies over every (function, counterpart, size)
    tally = collections.Counter()
    apart = collections.Counter()
    losses, close, failures, skipped, disagreements = [], [], [], [], []
    over_cap = []
    summary_rows = []  # per like-for-like series: worst ratio and where, crossovers
    for (o, fam), s in series.items():
        for py, by_x in s["pairs"].items():
            pts = []
            lfl = None
            for x in sorted(by_x):
                pp, p = by_x[x]
                g, rec = s["x"][x]
                lfl = like_for_like(pp)
                r = p.get("ratio_median")
                if p.get("skipped"):
                    skipped.append((o, py, fam, x, g, p["skipped"]))
                    continue
                if p.get("over_cap"):
                    over_cap.append((o, py, fam, x, g, p["over_cap"]))
                for side, iid in (("ours", o), ("py", py)):
                    e = rec["impls"].get(f"{side}:{iid}", {}).get("error")
                    if e and (side, iid, g["id"]) not in {(f[0], f[1], f[2]["id"]) for f in failures}:
                        failures.append((side, iid, g, e))
                if p.get("agree") is False and r is not None:
                    disagreements.append((o, py, fam, x, g, p))
                if r is None:
                    continue
                pts.append((x, r))
                if not lfl:
                    apart[reference_kind(pp)] += 1
                    continue
                tally["faster" if r > 1 else "not faster"] += 1
                if r < 1:
                    losses.append((r, o, py, fam, x, g, rec))
                elif r < CLOSE:
                    close.append((r, o, py, fam, x, g, rec))
            if lfl and pts:
                worst = min(pts, key=lambda t: t[1])
                summary_rows.append((o, py, fam, worst, max(pts, key=lambda t: t[1]), crossovers(pts), len(pts)))

    pyw, nw = meta["python_worker"], meta["node_worker"]
    loads = [v for g in R["groups"] for v in (g.get("load_before", [None])[0], g.get("load_after", [None])[0]) if v is not None]
    pr = meta["protocol"]
    L = []
    w = L.append
    w("# topolab TDA against its Python counterparts across input sizes")
    w("")
    w(f"Generated by `sweep_report.py` from `results/{pathlib.Path(args.results).name}` (run `{meta['label']}`, "
      f"{meta['started']} to {meta.get('finished', '?')}). The same harness, inputs and protocol as "
      "[RESULTS.md](RESULTS.md) (two sizes per function, S and L), run on every family at 6 to 9 sizes from tiny "
      "inputs to L or beyond; how the sizes were chosen and how to re-run: [README.md](README.md#size-sweeps).")
    w("")
    w("## Run")
    w("")
    w(f"- Machine: {meta['system']['cpu']}, {meta['system']['ncpu']} logical CPUs, {meta['system']['platform']}.")
    if loads:
        w(f"- Load average (1 min) while the groups ran: {min(loads):.1f} to {max(loads):.1f}, median "
          f"{statistics.median(loads):.1f}. Other jobs and agents were running; every implementation is single-threaded "
          "and the rounds alternate, so a load spike lands on both sides.")
    w(f"- Ours: Node {nw['node']} (V8 {nw['v8']}), flags `{' '.join(nw['execArgv'])}`. Build `{meta['dist']}`: "
      f"{git_info(meta.get('dist_git'), meta['dist'])}; wasm sha256 "
      + ", ".join(f"`{k}` {v[:12]}" for k, v in meta.get("dist_files", {}).items()) + ".")
    by_build = collections.OrderedDict()
    for g in R["groups"]:
        by_build.setdefault(group_build(g, meta), set()).add(g["id"].split(".")[0])
    for mr in meta.get("merged_runs", []):
        mloads = [v for v in ((mr.get("load_start") or [None])[0], (mr.get("load_end") or [None])[0]) if v is not None]
        w(f"- Re-measured later and merged into this file (`run_bench.py --merge-into`): run `{mr['label']}` "
          f"({mr['started']} to {mr.get('finished', '?')}), groups matching `{mr['only']}` ({len(mr['groups'])}), on "
          f"engine build `{mr['build']}`: {git_info(mr.get('dist_git'))}; wasm sha256 "
          + ", ".join(f"`{k}` {v[:12]}" for k, v in (mr.get("dist_files") or {}).items())
          + f"; Node {mr.get('node')}"
          + ("; Python libraries as above" if (mr.get("python_versions") or {}) == pyw["versions"] else
             "; Python libraries that differ from the line below: " + ", ".join(
                 f"{k} {v}" for k, v in (mr.get("python_versions") or {}).items() if pyw["versions"].get(k) != v))
          + (f"; load {min(mloads):.1f} to {max(mloads):.1f}" if mloads else "") + ".")
    w("- Engine build of each group (the commit of the measured build's tree; every table below names its own): "
      + "; ".join(f"`{b}` for {', '.join(f'`{f}`' for f in sorted(fams))}" if len(by_build) > 1 else f"`{b}` for all"
                  for b, fams in by_build.items()) + ".")
    vers = pyw["versions"]
    w(f"- Python {vers['python']} (`{pyw['executable']}`), single-threaded "
      f"({', '.join(f'{k}={v}' for k, v in pyw['threads_env'].items())}). Libraries: "
      + "; ".join(f"{k} {v}" for k, v in vers.items() if k != "python" and v) + ".")
    w(f"- Protocol (README.md): same input files and parameters on both sides; only the library call and the object "
      f"it returns are timed; warmup once (twice under {pr['warm_twice_below_ms']} ms); {pr['runs']} measured rounds "
      f"({pr.get('mid_runs', pr['runs'])} when a warmup took over {pr.get('mid_runs_above_ms', 0) / 1000:.0f} s, "
      f"{pr['few_runs']} over {pr['few_runs_above_ms'] / 1000:.0f} s); rounds alternate the order of the "
      "implementations; a full garbage collection before every timed batch, outside the timer; agreement checked on "
      "the output of the last run at every size, outside the timer. **Batches**: a call that takes less than "
      f"{pr.get('target_batch_ms')} ms is timed as a batch of back-to-back calls lasting about "
      f"{pr.get('target_batch_ms')} ms, on both sides (the batch size is calibrated per implementation after the "
      "warmups); the time per call is the batch time divided by the number of calls. **Time cap**: an implementation "
      f"whose call takes over {pr.get('cap_ms', 0) / 1000:.0f} s is run once more for its result only and skipped at "
      "larger sizes; sizes known to be past the cap were left out of the plan (persim's bottleneck above 500 pairs, "
      "Dionysus above 400 zigzag points; the exact Wasserstein solver refuses diagrams over 4,095 points a side by "
      "design, so its sweep ends at 4,000).")
    w("")
    w("## Summary")
    w("")
    n_cmp = sum(tally.values())
    n_series = len(summary_rows)
    w(f"- {n_cmp} like-for-like comparisons (function x Python counterpart x size, {n_series} function x counterpart "
      f"series): ours faster (Python median / ours median > 1) in **{tally['faster']}**, not faster in "
      f"**{tally['not faster']}**. Of the faster ones, {len(close)} are within 10% (ratio below {CLOSE}). "
      "Timed for reference, not counted: " + (", ".join(f"{k} ({v})" for k, v in apart.items()) or "none") + ".")
    fn_sizes = collections.defaultdict(set)
    for r, o, py, fam, x, g, rec in losses:
        fn_sizes[(o, fam)].add(x)
    w(f"- (function, size) points where ours is not faster than every like-for-like counterpart: "
      f"**{sum(len(v) for v in fn_sizes.values())}**"
      + (" (" + "; ".join(f"{pretty(o)} [{fam}] at {', '.join(fmt_x(x) for x in sorted(xs))}"
                          for (o, fam), xs in sorted(fn_sizes.items())) + ")" if fn_sizes else "") + ".")
    crossing = [r for r in summary_rows if r[5]]
    w(f"- Series whose ratio crosses 1 between two sizes: {len(crossing)}"
      + (" (" + "; ".join(f"{pretty(o)} vs {py}: " + ", ".join(
          f"{'below' if lo else 'above'} about {fmt_x(xx)} {series[(o, fam)]['x'][x0][0]['unit']} ours is slower"
          for x0, x1, xx, lo in cr) for o, py, fam, _w, _b, cr, _n in crossing) + ")" if crossing else "") + ".")
    if failures:
        w(f"- Calls that returned no result: {len(failures)} (listed under Not faster, failures).")
    if over_cap or skipped:
        w(f"- Over the time cap: {len(over_cap)} comparisons measured on one call; skipped past the cap: {len(skipped)}.")
    w(f"- Outputs that disagree beyond the tolerance: {len(disagreements)} (function x counterpart x size), listed "
      "with what investigating them found under Disagreements.")
    w("")
    w("## Not faster, close calls, failures")
    w("")
    w(f"Every like-for-like comparison in which ours is not faster (Python median / ours median < 1), slowest first "
      f"({len(losses)}):")
    w("")
    if losses:
        w("| function | counterpart | size | ours (ms) | Python (ms) | ratio |" + (" before |" if args.previous else ""))
        w("|---|---|---|---:|---:|---:|" + ("---:|" if args.previous else ""))
        for r, o, py, fam, x, g, rec in sorted(losses, key=lambda t: t[0]):
            om, pm = rec["impls"][f"ours:{o}"]["stats"]["median"], rec["impls"][f"py:{py}"]["stats"]["median"]
            b = prev.get((o, py, fam, x))
            w(f"| {pretty(o)} | {py} | {g['short']} | {fmt_t(om)} | {fmt_t(pm)} | {fmt_ratio(r)} |"
              + (f" {fmt_ratio(b)} |" if args.previous else ""))
    else:
        w("None.")
    w("")
    w(f"Faster by less than 10% (ratio 1 to {CLOSE}), closest first ({len(close)}):")
    w("")
    if close:
        for r, o, py, fam, x, g, rec in sorted(close, key=lambda t: t[0]):
            om, pm = rec["impls"][f"ours:{o}"]["stats"]["median"], rec["impls"][f"py:{py}"]["stats"]["median"]
            w(f"- {pretty(o)} vs {py}, {g['short']}: x{fmt_ratio(r)} ({fmt_t(om)} ms against {fmt_t(pm)} ms)")
    else:
        w("None.")
    if failures:
        w("")
        w("Calls that did not return a result:")
        w("")
        for side, iid, g, e in failures:
            w(f"- {'ours ' + pretty(iid) if side == 'ours' else 'Python ' + iid}, {g['short']}: {e.splitlines()[0][:300]}")
    if over_cap:
        w("")
        w("Measured on one call (over the time cap):")
        w("")
        for o, py, fam, x, g, who in over_cap:
            w(f"- {pretty(o)} vs {py}, {g['short']}: {' and '.join('ours' if s == 'ours' else 'Python' for s in who)}")
    w("")
    w("## Overview: the worst size of every series")
    w("")
    w("One row per like-for-like (function, counterpart, input family): the smallest and the largest ratio over the "
      "sizes, where they occur, the crossover if the ratio crosses 1, and the engine build the row was measured on.")
    w("")
    w("| function | counterpart | sizes | worst ratio (at) | best ratio (at) | crossover | build |")
    w("|---|---|---:|---:|---:|---|---|")

    def fam_key(o):
        base = o.split(":")[0]
        return (order.index(family_of.get(base, "Other")), pos.get(base, 999), o)
    for o, py, fam, worst, best, cr, n in sorted(summary_rows, key=lambda r: (fam_key(r[0]), r[2], r[1])):
        unit = next(iter(series[(o, fam)]["x"].values()))[0]["unit"]
        crs = "; ".join(f"about {fmt_x(xx)} {unit} (ours slower {'below' if lo else 'above'})" for _, _, xx, lo in cr) or "none"
        w(f"| {pretty(o)} | {py} | {n} | **{fmt_ratio(worst[1])}** ({fmt_x(worst[0])}) | {fmt_ratio(best[1])} "
          f"({fmt_x(best[0])}) | {crs} | {', '.join(f'`{b}`' for b in builds_of(series[(o, fam)], meta, py))} |")
    w("")
    w("## Results by function")
    w("")
    w("Median time per call in milliseconds; **ratio** = Python median / ours median (above 1 ours is faster)"
      + (f", then in parentheses the ratio of run `{prev_meta['label']}` ({git_info(prev_meta.get('dist_git'), prev_meta['dist'])}) "
         "at the same size"
         + (" (that run measured the 0.2 API; each row shows the 0.2 row it continues, with the same counterpart: "
            "the typed-array form where both were timed, `PREVIOUS_02` in `sweep_report.py`; (-) where the 0.2 API "
            "had no such row)" if "functions" not in (P_.get("public") or {}) else "")
         if args.previous else "")
      + ". Counterparts marked *ref.* are timed for reference and not counted. **agreement**: `same` when every "
      "counterpart's output agreed at that size within its tolerance (RESULTS.md lists the tolerances), else what "
      "differed.")
    w("")
    by_fam = collections.OrderedDict((t, []) for t in order)
    for (o, fam), s in series.items():
        by_fam[family_of.get(o.split(":")[0], "Other")].append((o, fam, s))
    for t in by_fam:
        by_fam[t].sort(key=lambda r: (pos.get(r[0].split(":")[0], 999), r[0], r[1]))
    for t, items in by_fam.items():
        if not items:
            continue
        w(f"### {t}")
        w("")
        for o, fam, s in items:
            pys = list(s["pairs"])
            first = next(iter(s["x"].values()))[0]
            w(f"#### {pretty(o)} on `{fam}`: {FAMILY_TITLES.get(fam, first['label'])}")
            w("")
            for py in pys:
                pp = next(iter(s["pairs"][py].values()))[0]
                w(f"- `{py}`{' (*ref.*)' if not like_for_like(pp) else ''}: {cases.PY.get(py, py)}"
                  + (f". Note: {pp['note']}" if pp.get("note") else ""))
            w("")
            w("Engine build: " + ", ".join(f"`{b}`" for b in builds_of(s, meta)) + ".")
            w("")
            head = "| size | input | ours |" + "".join(f" `{py}`{' *ref.*' if not like_for_like(next(iter(s['pairs'][py].values()))[0]) else ''} | ratio |" for py in pys) + " agreement |"
            w(head)
            w("|---:|---|---:|" + "---:|---:|" * len(pys) + "---|")
            for x in sorted(s["x"]):
                g, rec = s["x"][x]
                ro = rec["impls"].get(f"ours:{o}", {})
                so = ro.get("stats") or {}
                cells = [fmt_x(x), g["short"], fmt_t(so.get("median")) if so else ("failed" if ro.get("error") else "-")]
                agree = []
                for py in pys:
                    hit = s["pairs"][py].get(x)
                    if not hit:
                        cells += ["", ""]
                        continue
                    pp, p = hit
                    rp = rec["impls"].get(f"py:{py}", {})
                    sp = rp.get("stats") or {}
                    if p.get("skipped"):
                        cells += ["skipped", "-"]
                        continue
                    cells.append(fmt_t(sp.get("median")) if sp else ("failed" if rp.get("error") else "-"))
                    r = p.get("ratio_median")
                    rc = fmt_ratio(r) if r is not None else "-"
                    if r is not None and like_for_like(pp) and r < 1:
                        rc = f"**{rc}**"
                    if args.previous:
                        b = prev.get((o, py, fam, x))
                        rc += f" ({fmt_ratio(b)})" if b is not None else " (-)"
                    cells.append(rc)
                    if p.get("agree") is not True:
                        agree.append(f"{py}: {short_agreement(p, pp['cmp'])}")
                cells.append("same" if not agree else "; ".join(agree).replace("|", "\\|")[:300])
                w("| " + " | ".join(cells) + " |")
            crs = []
            for py in pys:
                pts = [(x, s["pairs"][py][x][1].get("ratio_median")) for x in sorted(s["pairs"][py])]
                for x0, x1, xx, lo in crossovers([p for p in pts if p[1] is not None]):
                    crs.append(f"vs `{py}` between {fmt_x(x0)} and {fmt_x(x1)} (about {fmt_x(xx)}; ours slower "
                               f"{'below' if lo else 'above'})")
            w("")
            w("Crossover: " + ("; ".join(crs) if crs else "none (the ratio stays on one side of 1 at every size)") + ".")
            w("")
    w("## Disagreements")
    w("")
    if not disagreements:
        w("None.")
    causes = collections.OrderedDict()
    for o, py, fam, x, g, p in disagreements:
        entry = investigation(g["id"], g["data"], o, py, sl)
        key = id(entry) if entry else ("open", o, py)
        causes.setdefault(key, (entry, []))[1].append((o, py, g, p))
    for entry, hits in causes.values():
        w(f"### {entry['title'] if entry else 'NOT YET INVESTIGATED: ' + hits[0][0] + ' vs ' + hits[0][1]}")
        w("")
        for o, py, g, p in hits:
            w(f"- `{o}` vs {py}, {g['short']}: {p['detail']}.")
        w("")
        w(entry["text"] if entry else "**Not investigated yet.**")
        w("")
    pathlib.Path(args.out).write_text("\n".join(L) + "\n")
    print(f"wrote {args.out}: {len(series)} tables, {n_cmp} like-for-like comparisons, {len(losses)} not faster, "
          f"{len(disagreements)} disagreements")


if __name__ == "__main__":
    main()
