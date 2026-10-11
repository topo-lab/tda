#!/usr/bin/env python3
"""Run the @topolab/tda-wasm vs Python comparison and write results/<label>.json.

    python run_bench.py --dist <@topolab/tda-wasm dist dir> [--label NAME] [--out-dir DIR]
                        [--only REGEX] [--merge-into RESULTS.json] [--python PY] [--node NODE]

`--out-dir DIR` writes <label>.json, the per-group files and the worker log
under DIR instead of results/ and tmp/ here.

`--merge-into RESULTS.json` re-runs a subset of an earlier run (the groups
`--only` selects) and writes them into that file: each of its groups the run
measured again is replaced, every other group is kept as it was, and the
merged run is listed under `meta.merged_runs` (build, wasm sha256, versions,
load). Every group records the engine build it was measured on (`build`:
commit of the dist's tree), so a report can tell which rows came from which
build. The run's own <label>.json is written as usual.

One Python worker (py_worker.py) and one Node worker (js_worker.mjs) stay up for
the whole run; each loads its library once. For every group (one input at one
size) both workers prepare their calls outside the timer, then:

  * warmups: every implementation once, then once more in reverse order if
    its first call took under 1 s;
  * measured rounds: 7 (3 for an implementation whose warmup took over 3 s);
    within a round all implementations of the group run one after another,
    Python and ours interleaved, and the order is reversed every round, so
    each side goes first in alternate rounds;
  * the result of the last measured run is kept and summarized OUTSIDE the
    timer, and the orchestrator checks agreement for every pair in cases.py.

The load average is recorded before and after every group.

    python run_bench.py --plan sweep --dist <dir> [--label sweep] ...

runs the size sweeps (cases.SWEEP_GROUPS, every family on 6 to 9 sizes; report:
sweep_report.py -> SWEEP.md) with the same rules plus three for the range of
sizes:

  * batches: a call that takes less than TARGET_BATCH_MS is timed in batches of
    `reps` back-to-back calls (time per call = batch time / reps), on both
    sides; `reps` is calibrated per implementation after the warmups so a batch
    lasts about TARGET_BATCH_MS. A single call of a few microseconds right after
    a full garbage collection measures cold caches more than the call; the batch
    measures the cost of calling the function repeatedly, which is what a user
    pays. The garbage collection still runs before every batch, outside the timer;
  * fewer rounds for big sizes: 7 measured rounds, 5 when a warmup took over 1 s,
    3 over 3 s;
  * a time cap: an implementation whose call takes over CAP_MS (about 10 s) is
    run once more for its result and not measured further, and is skipped at the
    larger sizes of the same family. Sizes past the cap of a counterpart were
    left out of the plan where the S/L runs already showed it (persim's bottleneck
    above 500 pairs, Dionysus above 400 zigzag points).
"""
import argparse
import datetime
import json
import math
import os
import pathlib
import platform
import re
import select
import shutil
import statistics
import subprocess
import sys
import time

import numpy as np

HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import cases  # noqa: E402

THREAD_ENV = {k: "1" for k in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS",
                               "VECLIB_MAXIMUM_THREADS", "NUMEXPR_NUM_THREADS")}
CALL_TIMEOUT_S = 1800
WARM_TWICE_BELOW_MS = 1000
FEW_RUNS_ABOVE_MS = 3000
RUNS, FEW_RUNS = 7, 3
# size sweeps (--plan sweep)
TARGET_BATCH_MS = 25
MAX_REPS = 100000
MID_RUNS, MID_RUNS_ABOVE_MS = 5, 1000
CAP_MS = 10000
KEEP_TMP = False


class WorkerError(RuntimeError):
    def __init__(self, msg, restarted=False):
        super().__init__(msg)
        self.restarted = restarted


class Worker:
    def __init__(self, name, argv, env, log):
        self.name, self.argv, self.env, self.log = name, argv, env, log
        self.start()

    def start(self):
        self.proc = subprocess.Popen(self.argv, stdin=subprocess.PIPE, stdout=subprocess.PIPE, stderr=self.log,
                                     env=self.env, text=True, bufsize=1, cwd=HERE)

    def call(self, req, timeout=CALL_TIMEOUT_S):
        self.proc.stdin.write(json.dumps(req) + "\n")
        self.proc.stdin.flush()
        ready, _, _ = select.select([self.proc.stdout], [], [], timeout)
        if not ready:
            self.proc.kill()
            self.proc.wait()
            self.start()
            raise WorkerError(f"{self.name}: no reply to {req.get('cmd')} {req.get('impl', '')} within {timeout} s (killed)",
                              restarted=True)
        line = self.proc.stdout.readline()
        if not line:
            code = self.proc.wait()
            self.start()
            raise WorkerError(f"{self.name} exited (code {code}) during {req.get('cmd')} {req.get('impl', '')}",
                              restarted=True)
        rep = json.loads(line)
        if not rep.get("ok"):
            raise WorkerError(f"{self.name}: {rep.get('error')}\n{rep.get('trace', '')}")
        return rep

    def close(self):
        try:
            self.proc.stdin.close()
            self.proc.wait(timeout=30)
        except Exception:
            self.proc.kill()


def load_rows(s):
    return np.fromfile(s["file"], dtype=np.float64).reshape(s["shape"])


def fnum(x):
    return float(x) if not isinstance(x, str) else float(x.replace("Infinity", "inf"))


# ---------------------------------------------------------------------------
# agreement checks (outside every timer)
# ---------------------------------------------------------------------------
REL = {"exact": 0.0, "f64": 1e-12, "f32": 1e-6}


def _finite_scale(*arrs):
    m = 0.0
    for a in arrs:
        a = np.asarray(a, dtype=np.float64)
        a = a[np.isfinite(a)]
        if a.size:
            m = max(m, float(np.max(np.abs(a))))
    return m or 1.0


def compare_diagram(sa, sb, tol, dims=None):
    """Per dimension: essential count and births, finite pair count (pairs longer
    than the tolerance), total finite persistence, and the largest deviation of
    matched pairs (sorted match, else the bottleneck distance)."""
    import gudhi
    A, B = load_rows(sa), load_rows(sb)
    scale = _finite_scale(A[:, 1:], B[:, 1:])
    tabs = REL[tol] * scale
    alldims = sorted(set(A[:, 0].astype(int)) | set(B[:, 0].astype(int)))
    dims = alldims if dims is None else dims
    ok, parts, worst, tp_worst = True, [], 0.0, 0.0
    for d in dims:
        Ad, Bd = A[A[:, 0] == d][:, 1:], B[B[:, 0] == d][:, 1:]
        ea, eb = np.sort(Ad[~np.isfinite(Ad[:, 1]), 0]), np.sort(Bd[~np.isfinite(Bd[:, 1]), 0])
        fa, fb = Ad[np.isfinite(Ad[:, 1])], Bd[np.isfinite(Bd[:, 1])]
        fa, fb = fa[fa[:, 1] - fa[:, 0] > tabs], fb[fb[:, 1] - fb[:, 0] > tabs]
        tpa, tpb = float((fa[:, 1] - fa[:, 0]).sum()), float((fb[:, 1] - fb[:, 0]).sum())
        tp_worst = max(tp_worst, abs(tpa - tpb) / max(abs(tpa), abs(tpb), 1e-300))
        if len(ea) != len(eb):
            ok = False
            parts.append(f"H{d}: essential {len(ea)} vs {len(eb)}")
            continue
        if len(ea):
            worst = max(worst, float(np.max(np.abs(ea - eb))))
        if len(fa) == len(fb):
            sa_ = fa[np.lexsort((fa[:, 1], fa[:, 0]))]
            sb_ = fb[np.lexsort((fb[:, 1], fb[:, 0]))]
            dev = float(np.max(np.abs(sa_ - sb_))) if len(fa) else 0.0
            if dev > tabs:
                dev = float(gudhi.bottleneck_distance(fa, fb))
            worst = max(worst, dev)
            parts.append(f"H{d} {len(fa)}+{len(ea)}")
        else:
            ok = False
            dev = float(gudhi.bottleneck_distance(fa, fb)) if len(fa) and len(fb) else float("nan")
            parts.append(f"H{d}: {len(fa)} vs {len(fb)} finite pairs (bottleneck {dev:.3g})")
            worst = max(worst, dev if dev == dev else 0.0)
    if worst > tabs:
        ok = False
    detail = (", ".join(parts) + f"; total persistence rel. dev. {tp_worst:.1g}; max pair deviation {worst:.2g}"
              + (f" (tolerance {tabs:.2g})" if tol != "exact" else " (exact)"))
    return ok, detail


def _rel_dev(a, b):
    """Per-value relative deviation; equal values (infinities included) give 0."""
    a, b = np.asarray(a, dtype=np.float64), np.asarray(b, dtype=np.float64)
    out = np.zeros(a.shape)
    same = (a == b)
    diff = ~same
    if diff.any():
        den = np.maximum(np.abs(a[diff]), np.abs(b[diff]))
        out[diff] = np.where(np.isfinite(den), np.abs(a[diff] - b[diff]) / np.where(den > 0, den, 1.0), np.inf)
    return out


def compare_complex(sa, sb, tol, same_complex=True):
    A, B = load_rows(sa), load_rows(sb)
    da, db = np.bincount(A[:, 0].astype(int)), np.bincount(B[:, 0].astype(int))
    if not same_complex:
        return None, (f"different complexes by design: {len(A):,} simplices per dim {da.tolist()} vs "
                      f"{len(B):,} per dim {db.tolist()}")
    if len(da) != len(db) or np.any(da != db):
        return False, f"simplices per dim {da.tolist()} vs {db.tolist()}"
    keyed = bool((A[:, 1] >= 0).any() and (B[:, 1] >= 0).any())
    if keyed:
        A = A[np.lexsort((A[:, 4], A[:, 3], A[:, 2], A[:, 1], A[:, 0]))]
        B = B[np.lexsort((B[:, 4], B[:, 3], B[:, 2], B[:, 1], B[:, 0]))]
        nk = int(np.any(A[:, :5] != B[:, :5], axis=1).sum())
        if nk:
            return False, f"same counts per dim {da.tolist()} but {nk:,} simplices differ by vertex set"
        rel = _rel_dev(A[:, 5], B[:, 5])
        how = "simplices matched by vertex set"
    else:
        fa = A[np.lexsort((A[:, 5], A[:, 0]))][:, 5]
        fb = B[np.lexsort((B[:, 5], B[:, 0]))][:, 5]
        rel = _rel_dev(fa, fb)
        how = "sorted values (cells carry no vertex labels)"
    lim = REL[tol]
    worst = float(rel.max()) if rel.size else 0.0
    over = int((rel > lim).sum())
    ok = over == 0
    detail = (f"{len(A):,} simplices per dim {da.tolist()} identical ({how}); max rel. value deviation {worst:.2g}"
              + ("" if ok else f", {over:,} values over {lim:g}"))
    return ok, detail


def compare_array(sa, sb, tol, scale=1.0, grid_step=None):
    a, b = load_rows(sa).ravel(), load_rows(sb).ravel() * scale
    if a.shape != b.shape:
        return False, f"shapes {sa['shape']} vs {sb['shape']}"
    m = _finite_scale(a, b)
    dev = float(np.max(np.abs(a - b))) if a.size else 0.0
    if tol == "exact":
        return bool(np.array_equal(a, b)), f"{a.size:,} values, max deviation {dev:.2g} (exact)"
    if tol == "grid":
        lim = 0.5 * grid_step + 1e-12
        return dev <= lim, f"{a.size:,} values, max deviation {dev:.3g} (bound: half a grid step, {lim:.3g})"
    if tol == "approx":
        return None, f"{a.size:,} values, max deviation {dev / m:.2%} of the maximum"
    lim = REL[tol] * m
    return dev <= lim, f"{a.size:,} values, max deviation {dev:.2g} (tolerance {lim:.2g})"


def compare_scalar(sa, sb, tol, ref=None):
    a, b = fnum(sa["value"]), fnum(sb["value"])
    if tol in ("hera", "gap"):
        r = fnum(ref["value"])
        ea, eb = (a - r) / r, (b - r) / r
        if tol == "gap":
            return None, f"ours {a:.6g}, exact {r:.6g}: greedy is {ea:+.2%} from the exact distance"
        ok = abs(ea) <= 0.01 + 1e-12 and abs(eb) <= 0.01 + 1e-12
        return ok, f"ours {a:.10g} ({ea:+.2e} vs exact), Python {b:.10g} ({eb:+.2e}); Hera guarantee 1e-2"
    dev = abs(a - b) / max(abs(a), abs(b), 1e-300)
    if tol == "tight":  # Python's solver allowed a 1e-6 relative error
        return dev <= 1e-6 + 1e-12, f"ours {a:.12g}, Python {b:.12g} (rel. dev. {dev:.1e}; bound 1e-6)"
    if tol == "within1pc":  # Python's solver allowed a 1% relative error, ours is exact
        return dev <= 0.01 + 1e-12, f"ours {a:.12g}, Python {b:.12g} (rel. dev. {dev:.1e}; bound 1e-2)"
    return dev <= max(REL[tol], 1e-12), f"ours {a:.12g}, Python {b:.12g} (rel. dev. {dev:.1e})"


def compare_bars(sa, sb, mapping, zigzag_name):
    A, B = load_rows(sa), load_rows(sb)
    if mapping == "filtration":
        filt = cases_load(f"{zigzag_name}_filtration")
        bi = filt[B[:, 1].astype(int)]
        di = np.where(np.isfinite(B[:, 2]), filt[np.minimum(np.nan_to_num(B[:, 2], posinf=0).astype(int), len(filt) - 1)], np.inf)
        B = np.column_stack([B[:, 0], bi, di])
        B = B[B[:, 2] > B[:, 1]]
        A = A[A[:, 2] > A[:, 1]]
    key = lambda M: M[np.lexsort((M[:, 2], M[:, 1], M[:, 0]))]
    same = A.shape == B.shape and np.array_equal(key(A), key(B))
    per = lambda M: np.bincount(M[:, 0].astype(int)).tolist() if len(M) else []
    detail = f"bars per dim {per(A)} vs {per(B)}" + ("" if same else " - DIFFERENT multisets")
    return same, detail


def compare_kfold(sa, sb, tol):
    a = json.loads(pathlib.Path(sa["file"]).read_text())
    b = json.loads(pathlib.Path(sb["file"]).read_text())
    va = [tuple(v) for v in a["vertices"]]
    vb = [tuple(v) for v in b["vertices"]]
    if va != vb:
        return False, f"mosaic vertices {len(va):,} vs {len(vb):,}; sets differ ({len(set(va) ^ set(vb))} not shared)"
    detail = f"{len(va):,} order-k mosaic vertices identical"
    ok = True
    if sa.get("has_radii") and all(r is not None for r in a["radii"]):
        ra = np.array([float(r) for r in a["radii"]])
        rb = np.array([float(r) for r in b["radii"]])
        fin = np.isfinite(ra)
        rel = _rel_dev(ra[fin], rb[fin])
        dev = float(rel.max()) if rel.size else 0.0
        over = int((rel > 1e-12).sum())
        ok = over == 0
        detail += f", vertex radii max rel. deviation {dev:.1e}" + (f" ({over} of {rel.size:,} over 1e-12)" if over else "")
        if (~fin).any():
            bound = float((sa.get("diagnostics") or {}).get("squaredRadiusBound", float("nan")))
            above = bool(np.all(rb[~fin] > bound))
            ok = ok and above
            detail += (f"; {int((~fin).sum())} vertex radii clamped to +Infinity by ours (documented clamp), "
                       f"reference values {'all' if above else 'NOT all'} above the bound {bound:.4g}")
    else:
        detail += " (this form returns no radii)"
    cb = sb.get("cells_by_dim") or {}
    detail += f"; reference mosaic cells by dim {[cb.get(str(d), cb.get(d, 0)) for d in range(4)]}"
    return ok, detail


def compare_voc(sa, sb):
    a = json.loads(pathlib.Path(sa["file"]).read_text())
    b = json.loads(pathlib.Path(sb["file"]).read_text())
    key = lambda c: (round(c["birth"], 12), round(c["death"], 12))
    ia = {}
    for c in a:
        ia.setdefault(key(c), []).append(c)
    matched = vol_same = bnd_same = 0
    for c in b:
        cands = ia.get(key(c))
        if not cands:
            continue
        matched += 1
        hit = next((x for x in cands if x["volume"] == c["volume"]), None)
        if hit:
            vol_same += 1
        if any(x["boundary"] == c["boundary"] for x in cands):
            bnd_same += 1
    ok = len(a) == len(b) == matched == vol_same == bnd_same
    return ok, (f"{len(a):,} vs {len(b):,} cycles; {matched:,} pairs matched, {vol_same:,} identical volumes, "
                f"{bnd_same:,} identical boundaries")


DATA_MAN = json.loads((HERE / "data" / "manifest.json").read_text())


def cases_load(name):
    m = DATA_MAN["datasets"][name]
    return np.fromfile(HERE / "data" / m["file"], dtype=m["dtype"]).reshape(m["shape"])


def compare(p, so, sp, group, py_sums):
    cmp, tol = p["cmp"], p["tol"]
    if cmp == "diagram":
        return compare_diagram(so, sp, tol, p.get("dims"))
    if cmp == "complex":
        return compare_complex(so, sp, "exact" if tol == "exact" else "f64", p.get("same_complex", True))
    if cmp == "complex+diagram":
        ok1, d1 = compare_complex(so["complex"], sp["complex"], "f64")
        ok2, d2 = compare_diagram(so["diagram"], sp["diagram"], tol)
        return ok1 and ok2, f"complex: {d1}; diagram: {d2}"
    if cmp == "array":
        step = None
        if tol == "grid":
            g = cases_load(group["data"]["grid"])
            step = float(g[1] - g[0])
        return compare_array(so, sp, tol, p.get("py_scale", 1.0), step)
    if cmp == "ints":
        # A dimension missing from one list (a diagram has one entry per dimension
        # of the whole complex, GUDHI's Betti numbers one per dimension present at
        # the value) reads as 0.
        a, b = list(so["values"]), list(sp["values"])
        n = max(len(a), len(b))
        return a + [0] * (n - len(a)) == b + [0] * (n - len(b)), f"{so['values']} vs {sp['values']}"
    if cmp == "scalar":
        return compare_scalar(so, sp, tol, py_sums.get(p.get("ref")))
    if cmp == "bars":
        return compare_bars(so, sp, p["map"], group["data"]["zigzag"])
    if cmp == "kfold":
        return compare_kfold(so, sp, tol)
    if cmp == "voc":
        return compare_voc(so, sp)
    raise ValueError(cmp)


# ---------------------------------------------------------------------------
# one group
# ---------------------------------------------------------------------------

def stats(ts):
    return {"min": min(ts), "median": statistics.median(ts), "runs": len(ts)} if ts else None


def run_group(g, py, js, outdir, log, sweep=False, skip=None):
    """One group. `sweep`: the size-sweep rules (batches, 5 rounds over 1 s, the time
    cap); `skip`: {(side, impl id): reason} for implementations not run at this size."""
    skip = skip or {}
    tmp = outdir / g["id"]
    if tmp.exists():
        shutil.rmtree(tmp)
    tmp.mkdir(parents=True)
    rec = {"id": g["id"], "family": g["family"], "size": g["size"], "label": g["label"], "params": g["params"],
           "x": g.get("x"), "unit": g.get("unit"),
           "data": g["data"], "load_before": os.getloadavg(), "started": datetime.datetime.now().isoformat(timespec="seconds"),
           "impls": {}, "pairs": []}
    workers = {"py": py, "ours": js}
    specs = {"py": [{"id": i, "data": g["py_data"], "params": g["params"]} for i in g["py"] if ("py", i) not in skip],
             "ours": [{"id": i, "data": g["data"], "params": g["params"]} for i in g["ours"] if ("ours", i) not in skip]}
    for side in ("py", "ours"):
        try:
            rep = workers[side].call({"cmd": "setup", "group": g["id"], "impls": specs[side]})
            rec[f"setup_ms_{side}"] = rep["setup_ms"]
        except Exception as ex:
            rec["error"] = f"setup {side}: {ex}"
            log(f"  !! setup {side} failed: {ex}")
            return rec
    order = []
    py_ids, our_ids = list(g["py"]), list(g["ours"])
    for k in range(max(len(py_ids), len(our_ids))):
        if k < len(py_ids):
            order.append(("py", py_ids[k]))
        if k < len(our_ids):
            order.append(("ours", our_ids[k]))
    R = {(s, i): {"side": s, "id": i, "warm_ms": [], "runs_ms": [], "cpu_ms": [], "error": None, "reps": 1,
                  "skipped": skip.get((s, i))} for s, i in order}
    order = [(s, i) for s, i in order if not R[(s, i)]["skipped"]]

    sums = {"py": {}, "ours": {}}

    def run(s, i, keep, bucket, reps=1):
        r = R[(s, i)]
        if r["error"]:
            return
        try:
            rep = workers[s].call({"cmd": "run", "impl": i, "keep": keep, "reps": reps})
            if bucket is None:  # calibration
                return rep["ms"]
            r[bucket].append(rep["ms"])
            if bucket == "runs_ms":
                r["cpu_ms"].append(rep["cpu_ms"])
            if keep:
                # Read the kept result now (outside the timer) and release it, so
                # it is not alive while other implementations are being timed.
                sums[s][i] = workers[s].call({"cmd": "summarize", "impl": i, "out": str(tmp)})["summary"]
        except WorkerError as ex:
            r["error"] = str(ex)[:2000]
            log(f"  !! {s} {i}: {str(ex)[:300]}")
            if ex.restarted:
                # the worker died or was killed and has been restarted: set the
                # surviving implementations of this group up again
                alive = [sp for sp in specs[s] if not R[(s, sp["id"])]["error"]]
                workers[s].call({"cmd": "setup", "group": g["id"], "impls": alive})
        except Exception as ex:
            r["error"] = str(ex)[:2000]
            log(f"  !! {s} {i}: {str(ex)[:300]}")

    for s, i in order:
        run(s, i, False, "warm_ms")
    for s, i in reversed(order):
        w = R[(s, i)]["warm_ms"]
        if w and w[0] < WARM_TWICE_BELOW_MS:
            run(s, i, False, "warm_ms")
    if not sweep:
        need = {k: (FEW_RUNS if (v["warm_ms"] and max(v["warm_ms"]) > FEW_RUNS_ABOVE_MS) else RUNS) for k in order
                for v in [R[k]]}
    else:
        need = {}
        for k in order:
            w = R[k]["warm_ms"]
            if not w:
                need[k] = RUNS
                continue
            if min(w) > CAP_MS:
                # over the time cap: one more call, for the result only
                need[k] = 1
                R[k]["over_cap"] = True
            elif max(w) > FEW_RUNS_ABOVE_MS:
                need[k] = FEW_RUNS
            elif max(w) > MID_RUNS_ABOVE_MS:
                need[k] = MID_RUNS
            else:
                need[k] = RUNS
            if min(w) < TARGET_BATCH_MS and not R[k]["error"]:
                # calibrate: a first batch of about a quarter of the target, then the reps
                # that make a batch last TARGET_BATCH_MS
                s, i = k
                guess = max(1, min(MAX_REPS, int(TARGET_BATCH_MS / 4 / max(min(w), 1e-4))))
                per = run(s, i, False, None, guess)
                if per:
                    R[k]["reps"] = max(1, min(MAX_REPS, math.ceil(TARGET_BATCH_MS / max(per, 1e-5))))
    for rnd in range(max(need.values(), default=0)):
        for s, i in (order if rnd % 2 == 0 else list(reversed(order))):
            if rnd < need[(s, i)]:
                run(s, i, rnd == need[(s, i)] - 1, "runs_ms", R[(s, i)]["reps"])
    for s, i in R:
        r = R[(s, i)]
        r["stats"] = stats(r["runs_ms"])
        r["cpu_over_wall"] = max((c / w for c, w in zip(r["cpu_ms"], r["runs_ms"]) if w > 0), default=None)
        r["summary"] = sums[s].get(i)
        rec["impls"][f"{s}:{i}"] = r
    for p in g["pairs"]:
        ro, rp = R[("ours", p["ours"])], R[("py", p["py"])]
        entry = {"ours": p["ours"], "py": p["py"], "note": p.get("note")}
        if ro["skipped"] or rp["skipped"]:
            entry["skipped"] = ro["skipped"] or rp["skipped"]
            entry["agree"], entry["detail"] = None, f"not run: {entry['skipped']}"
            rec["pairs"].append(entry)
            continue
        if ro.get("over_cap") or rp.get("over_cap"):
            entry["over_cap"] = [x for x, r_ in (("ours", ro), ("py", rp)) if r_.get("over_cap")]
        if ro["stats"] and rp["stats"]:
            entry["ratio_median"] = rp["stats"]["median"] / ro["stats"]["median"]
            entry["ratio_min"] = rp["stats"]["min"] / ro["stats"]["min"]
        so, sp = sums["ours"].get(p["ours"]), sums["py"].get(p["py"])
        if so is not None and sp is not None:
            try:
                ok, detail = compare(p, so, sp, g, sums["py"])
            except Exception as ex:
                ok, detail = False, f"comparison failed: {type(ex).__name__}: {ex}"
            entry["agree"], entry["detail"] = ok, detail
        else:
            entry["agree"], entry["detail"] = False, "no result: " + "; ".join(
                x for x in (ro["error"] and f"ours: {ro['error'][:300]}", rp["error"] and f"Python: {rp['error'][:300]}") if x)
        rec["pairs"].append(entry)
    rec["load_after"] = os.getloadavg()
    if sweep and not KEEP_TMP:
        shutil.rmtree(tmp, ignore_errors=True)
    rec["finished"] = datetime.datetime.now().isoformat(timespec="seconds")
    for s in ("py", "ours"):
        try:
            workers[s].call({"cmd": "teardown"})
        except Exception:
            pass
    return rec


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--dist", required=True)
    ap.add_argument("--label", default=None, help="results/<label>.json (default: run, or sweep with --plan sweep)")
    ap.add_argument("--out-dir", help="write <label>.json, tmp/ and the worker log here instead of results/ and tmp/")
    ap.add_argument("--plan", choices=("sl", "sweep"), default="sl",
                    help="sl: the S/L groups (RESULTS.md); sweep: the size sweeps (SWEEP.md)")
    ap.add_argument("--keep-tmp", action="store_true", help="sweep: keep the per-group result files (deleted by default)")
    ap.add_argument("--only", help="regex on group ids")
    ap.add_argument("--merge-into", help="a results JSON of the same plan: replace the groups this run measured in it, "
                                         "keep the others (re-running a subset, e.g. --only '^zigzag\\.')")
    ap.add_argument("--python", default=os.environ.get("BENCH_PYTHON", sys.executable))
    ap.add_argument("--node", default=os.environ.get("BENCH_NODE", shutil.which("node") or "node"))
    args = ap.parse_args()
    if args.merge_into:
        target = json.loads(pathlib.Path(args.merge_into).read_text())
        want = "sweep" if args.plan == "sweep" else "sl"
        if target["meta"].get("plan", "sl") != want:
            ap.error(f"--merge-into {args.merge_into}: a {target['meta'].get('plan', 'sl')} run, not {want}")
        if not args.only:
            ap.error("--merge-into needs --only (the groups to measure again)")
    global KEEP_TMP
    KEEP_TMP = args.keep_tmp
    sweep = args.plan == "sweep"
    if args.label is None:
        args.label = "sweep" if sweep else "run"

    outdir = pathlib.Path(args.out_dir).resolve() if args.out_dir else HERE / "results"
    outdir.mkdir(parents=True, exist_ok=True)
    tmproot = outdir / "tmp" if args.out_dir else HERE / "tmp"
    tmp = tmproot / args.label
    tmp.mkdir(parents=True, exist_ok=True)
    out = outdir / f"{args.label}.json"
    if args.merge_into and out.resolve() == pathlib.Path(args.merge_into).resolve():
        ap.error("--merge-into names this run's own output; give the subset run another --label")
    logf = open(tmproot / f"{args.label}.workers.log", "a")

    def log(msg):
        line = f"[{datetime.datetime.now():%H:%M:%S}] {msg}"
        print(line, flush=True)

    env = {**os.environ, **THREAD_ENV}
    py = Worker("python", [args.python, str(HERE / "py_worker.py")], env, logf)
    js_argv = [args.node, "--expose-gc", "--max-old-space-size=32000", str(HERE / "js_worker.mjs"),
               "--dist", str(pathlib.Path(args.dist).resolve())]
    js = Worker("node", js_argv, env, logf)
    hp, hj = py.call({"cmd": "hello"}), js.call({"cmd": "hello"})
    public = js.call({"cmd": "public"})
    sysinfo = {"platform": platform.platform(), "machine": platform.machine(),
               "cpu": subprocess.run(["sysctl", "-n", "machdep.cpu.brand_string"], capture_output=True, text=True).stdout.strip(),
               "ncpu": os.cpu_count()}
    result = {"meta": {"label": args.label, "started": datetime.datetime.now().isoformat(timespec="seconds"),
                       "dist": str(pathlib.Path(args.dist).resolve()),
                       "python_worker": hp, "node_worker": hj, "system": sysinfo, "load_start": os.getloadavg(),
                       "plan": args.plan,
                       "protocol": {"runs": RUNS, "few_runs": FEW_RUNS, "few_runs_above_ms": FEW_RUNS_ABOVE_MS,
                                    **({"mid_runs": MID_RUNS, "mid_runs_above_ms": MID_RUNS_ABOVE_MS,
                                        "target_batch_ms": TARGET_BATCH_MS, "max_reps": MAX_REPS, "cap_ms": CAP_MS}
                                       if sweep else {}),
                                    "warm_twice_below_ms": WARM_TWICE_BELOW_MS},
                       "dist_files": {f.name: _sha(f) for f in pathlib.Path(args.dist).glob("*.wasm")}},
              "public": public, "groups": []}
    result["meta"]["dist_git"] = git_state(pathlib.Path(args.dist).resolve())
    result["meta"]["harness_git"] = git_state(HERE)
    build = build_label(result["meta"]["dist_git"])
    roots = path_roots(args.dist, args.python)
    groups = [g for g in cases.plan(public, cases.SWEEP_GROUPS if sweep else None)
              if not args.only or re.search(args.only, g["id"])]
    over_cap = {}  # (family, side, impl) -> the size at which the implementation went over the cap
    result["meta"]["api"] = f"@topolab/tda-wasm {public.get('version')}"
    log(f"{len(groups)} groups; dist {args.dist}; load {os.getloadavg()}")
    for g in groups:
        t0 = time.time()
        log(f"group {g['id']}: {g['label']}")
        fam = g["id"].split(".")[0]
        skip = {(s, i): f"over the {CAP_MS / 1000:.0f} s cap at {over_cap[(fam, s, i)]}"
                for s, ids in (("py", g["py"]), ("ours", g["ours"])) for i in ids if (fam, s, i) in over_cap}
        rec = run_group(g, py, js, tmp, log, sweep=sweep, skip=skip)
        rec["build"] = build
        for k, r in rec.get("impls", {}).items():
            if r.get("over_cap"):
                s, i = k.split(":", 1)
                over_cap.setdefault((fam, s, i), g["size"])
        result["groups"].append(rec)
        for p in rec.get("pairs", []):
            ro, rp = rec["impls"].get(f"ours:{p['ours']}", {}), rec["impls"].get(f"py:{p['py']}", {})
            so, sp = ro.get("stats") or {}, rp.get("stats") or {}
            log(f"    {p['ours']:<52s} {so.get('median', float('nan')):10.2f} ms | {p['py']:<34s} "
                f"{sp.get('median', float('nan')):10.2f} ms | x{p.get('ratio_median', float('nan')):7.2f} | "
                f"{'ok' if p['agree'] else ('--' if p['agree'] is None else 'DISAGREE')} {p['detail'][:150]}")
        log(f"  done in {time.time() - t0:.0f} s, load {os.getloadavg()}")
        result["meta"]["finished"] = datetime.datetime.now().isoformat(timespec="seconds")
        result["meta"]["load_end"] = os.getloadavg()
        out.write_text(json.dumps(portable(result, roots), indent=1, default=str))
    py.close()
    js.close()
    log(f"wrote {out}")
    if args.merge_into:
        merge_into(pathlib.Path(args.merge_into), portable(result, roots), args.only, log)


def build_label(dist_git):
    """The engine build a group was measured on: the commit of the dist's tree (12 hex digits),
    `+dirty` when that tree had uncommitted changes to tracked files."""
    c = (dist_git or {}).get("commit") or "unknown"
    return c[:12] + ("+dirty" if (dist_git or {}).get("dirty") else "")


def merge_into(target_path, run, only, log):
    """Replace the groups of `target_path` that `run` measured again; keep every other group.
    The groups stay in the target's order (a group the target lacks is appended), and
    meta.merged_runs records what was merged from which build."""
    target = json.loads(target_path.read_text())
    for g in target["groups"]:  # groups recorded before per-group builds were: the run's build
        g.setdefault("build", build_label(target["meta"].get("dist_git")))
    new = {g["id"]: g for g in run["groups"]}
    replaced = [g["id"] for g in target["groups"] if g["id"] in new]
    added = [i for i in new if i not in {g["id"] for g in target["groups"]}]
    target["groups"] = [new.get(g["id"], g) for g in target["groups"]] + [new[i] for i in added]
    m = run["meta"]
    target["meta"].setdefault("merged_runs", []).append({
        "label": m["label"], "only": only, "started": m["started"], "finished": m.get("finished"),
        "build": build_label(m.get("dist_git")), "dist_git": m.get("dist_git"), "dist_files": m.get("dist_files"),
        "harness_git": m.get("harness_git"), "api": m.get("api"),
        "python_versions": m["python_worker"].get("versions"), "node": m["node_worker"].get("node"),
        "v8": m["node_worker"].get("v8"), "load_start": m.get("load_start"), "load_end": m.get("load_end"),
        "groups": replaced + added})
    target_path.write_text(json.dumps(target, indent=1, default=str))
    log(f"merged {len(replaced)} replaced + {len(added)} new groups into {target_path}")


def path_roots(dist, python=None):
    """(absolute prefix, shown as) pairs for portable(): a path in this checkout
    is recorded relative to its root, a build or Python environment outside it
    by a placeholder, so a results file names no local directory."""
    repo = HERE.parents[1]

    def shown(p, placeholder):
        p = pathlib.Path(p).resolve()
        try:
            rel = p.relative_to(repo)
        except ValueError:
            return placeholder
        return "" if rel == pathlib.Path(".") else str(rel)

    roots = {}
    for p, placeholder in ((dist, "<dist>"),
                           (python and pathlib.Path(python).parent.parent, "<python env>"),
                           (repo, ""), (pathlib.Path.home(), "~")):
        if p:
            for form in (os.path.abspath(p), str(pathlib.Path(p).resolve())):
                roots.setdefault(form, shown(p, placeholder) if p != pathlib.Path.home() else placeholder)
    return sorted(roots.items(), key=lambda kv: -len(kv[0]))


def portable(obj, roots):
    """Every string of obj with the prefixes of path_roots() replaced (file:// URLs too).
    A path in this checkout becomes relative to its root."""
    if isinstance(obj, dict):
        return {k: portable(v, roots) for k, v in obj.items()}
    if isinstance(obj, (list, tuple)):
        return [portable(v, roots) for v in obj]
    if not isinstance(obj, str):
        return obj
    for prefix, shown in roots:
        pat = r"(?:file://)?" + re.escape(prefix)
        if shown == "":
            obj = re.sub(pat + r"/", "", obj)
        obj = re.sub(pat + r"(?=/|$|[^\w.-])", (shown or ".").replace("\\", "\\\\"), obj)
    return obj


def _sha(f):
    import hashlib
    return hashlib.sha256(pathlib.Path(f).read_bytes()).hexdigest()


def git_state(path):
    """Branch, commit and dirty flag of the work tree holding `path`, read at run time."""
    def g(*a):
        return subprocess.run(["git", "-C", str(path), *a], capture_output=True, text=True).stdout.strip()
    try:
        return {"branch": g("rev-parse", "--abbrev-ref", "HEAD"), "commit": g("rev-parse", "HEAD"),
                "subject": g("log", "-1", "--format=%s"),
                "dirty": bool(g("status", "--porcelain", "--untracked-files=no"))}
    except Exception as ex:
        return {"error": str(ex)}


if __name__ == "__main__":
    main()
