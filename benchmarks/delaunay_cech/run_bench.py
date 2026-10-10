#!/usr/bin/env python3
"""Čech persistence: the Delaunay–Čech pipeline against GUDHI and against the
full Čech complex.

    python gen_inputs.py
    python run_bench.py <new dist> <base dist> [--rounds-small N] [--rounds-large N]
                        [--data DIR] [--out results.json]

<new dist> and <base dist> are dist/ directories of the 0.3 API (index.js,
tda.wasm). The recorded run (results.json, RESULTS.md) compared the 0.2
methods of this build with the build before the Delaunay–Čech change
(feat/engine-routing at 07d79435), whose pipeline computed on the full Čech
complex; with the 0.3 API both builds take the same calls, so base is
another 0.3 build and the comparison checks that it changed no answer.
`--data` defaults to ./data, `--out` to ./results.json.

Inputs: the 200- and 2,000-point noisy tori of benchmarks/python_comparison
(same bytes, checked by gen_inputs.py), radius <= 0.35 and <= 0.15, simplices
up to dimension 3, Z/2: the two cases that benchmark measured.

Implementations, each timed on its own library call and the result object it
returns, nothing else:
  gudhi      GUDHI DelaunayCechComplex(points, precision='fast')
             .create_simplex_tree(max_alpha_square=r**2, output_squared_values=False)
             (radii, as ours are) + compute_persistence(homology_coeff_field=2,
             persistence_dim_max=True) + persistence_intervals_in_dimension(d)
             for every d
  new        cechPersistence(points, { maxRadius: r, maxSimplexDim: 3, coeff: 2 })
             on the build under test: the Delaunay–Čech complex and its diagram
  base       the same call on the other build
  *Complex   cechComplex(points, { maxRadius: r, maxSimplexDim: 3 }), the full
             Čech complex itself, on both builds
Protocol: one persistent Python process (this one, single-threaded BLAS/OpenMP
variables set before numpy loads) and one persistent Node worker holding both
builds; a full garbage collection before every timed call, outside the timer;
a warmup call per implementation (two when it took under 1 s); then R rounds
in which every implementation runs once, in an order reversed every round.
Reported: min and median wall time, CPU time / wall time, the 1-minute load
average at the start, the end and its maximum over the rounds. The answers
are compared after the timed rounds: the new diagram against GUDHI's (pairs
per dimension, bottleneck), against the full Čech complex of the same build
through cechComplex + persistence (below dimension 3, bit for bit), and
against the other build's pipeline.
"""
import os

for var in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS",
            "VECLIB_MAXIMUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ[var] = "1"

import gc  # noqa: E402
import json  # noqa: E402
import math  # noqa: E402
import pathlib  # noqa: E402
import platform  # noqa: E402
import statistics  # noqa: E402
import subprocess  # noqa: E402
import sys  # noqa: E402
import time  # noqa: E402
from datetime import datetime, timezone  # noqa: E402

import gudhi  # noqa: E402
import numpy as np  # noqa: E402

HERE = pathlib.Path(__file__).resolve().parent
DATA = HERE / "data"


def shown(path, placeholder):
    """A build directory as recorded: relative to this checkout, else a placeholder
    (results name no local directory)."""
    try:
        return str(pathlib.Path(path).resolve().relative_to(HERE.parents[1]))
    except ValueError:
        return placeholder
CASES = [
    {"id": "S", "data": "torus3d_200", "n": 200, "r": 0.35},
    {"id": "L", "data": "torus3d_2000", "n": 2000, "r": 0.15},
]
IMPLS = ["gudhi", "new.cechPersistence", "base.cechPersistence",
         "new.cechComplex", "base.cechComplex"]


class NodeWorker:
    def __init__(self, new_dist, base_dist):
        self.proc = subprocess.Popen(
            ["node", "--expose-gc", "--max-old-space-size=32000", str(HERE / "js_worker.mjs"), new_dist, base_dist],
            stdin=subprocess.PIPE, stdout=subprocess.PIPE, text=True)
        self.hello = self.read()

    def read(self):
        line = self.proc.stdout.readline()
        if not line:
            raise RuntimeError("node worker exited")
        reply = json.loads(line)
        if not reply.get("ok"):
            raise RuntimeError(reply.get("error"))
        return reply

    def ask(self, **req):
        self.proc.stdin.write(json.dumps(req) + "\n")
        self.proc.stdin.flush()
        return self.read()


def gudhi_dcech(points, r):
    dc = gudhi.DelaunayCechComplex(points=points, precision="fast")
    st = dc.create_simplex_tree(max_alpha_square=r * r, output_squared_values=False)
    st.compute_persistence(homology_coeff_field=2, persistence_dim_max=True)
    return [st.persistence_intervals_in_dimension(d) for d in range(st.dimension() + 1)]


def run_gudhi(points, r):
    gc.collect()
    c0, t0 = time.process_time(), time.perf_counter()
    intervals = gudhi_dcech(points, r)
    t1, c1 = time.perf_counter(), time.process_time()
    return (t1 - t0) * 1000, (c1 - c0) * 1000, intervals


def triples_of_intervals(intervals):
    return sorted((d, float(b), float(e)) for d, arr in enumerate(intervals) for b, e in arr)


def triples_of_flat(flat):
    # JSON carries +Infinity as null
    inf = lambda v: math.inf if v is None else v
    return sorted((int(flat[i]), inf(flat[i + 1]), inf(flat[i + 2])) for i in range(0, len(flat), 3))


def ulp(x):
    return math.ulp(x) if math.isfinite(x) and x != 0 else 5e-324


def bottleneck(a, b, tol):
    """Smallest t <= tol matching a and b one to one (same dimension, both
    values within t), or None. Kuhn's augmenting paths over sorted candidates."""
    if len(a) != len(b):
        return None
    from bisect import bisect_left, bisect_right
    def dev(x, y):
        if x == y:
            return 0.0
        if not (math.isfinite(x) and math.isfinite(y)):
            return math.inf
        return abs(x - y)
    order = sorted(range(len(b)), key=lambda j: (b[j][0], b[j][1]))
    keys = [(b[j][0], b[j][1]) for j in order]
    edges = []
    for p in a:
        lo = bisect_left(keys, (p[0], p[1] - tol))
        hi = bisect_right(keys, (p[0], p[1] + tol))
        out = []
        for k in range(lo, hi):
            q = b[order[k]]
            c = max(dev(p[1], q[1]), dev(p[2], q[2]))
            if c <= tol:
                out.append((order[k], c))
        edges.append(out)
    sys.setrecursionlimit(max(10000, 4 * len(a)))

    def feasible(t):
        match_b = [-1] * len(b)
        seen = [-1] * len(b)  # stamp of the augmentation that visited j
        def aug(i, stamp):
            for j, c in edges[i]:
                if c > t or seen[j] == stamp:
                    continue
                seen[j] = stamp
                if match_b[j] < 0 or aug(match_b[j], stamp):
                    match_b[j] = i
                    return True
            return False
        return all(aug(i, i) for i in range(len(a)))

    costs = sorted({c for e in edges for _, c in e})
    if not costs:
        return 0.0 if not a else None
    if not feasible(costs[-1]):
        return None
    lo, hi = 0, len(costs) - 1
    while lo < hi:
        mid = (lo + hi) // 2
        if feasible(costs[mid]):
            hi = mid
        else:
            lo = mid + 1
    return costs[lo]


def per_dim(triples):
    out = {}
    for d, _, _ in triples:
        out[d] = out.get(d, 0) + 1
    return {str(k): out[k] for k in sorted(out)}


def summary(times):
    return {"min": min(times), "median": statistics.median(times), "runs": times}


def main():
    args = sys.argv[1:]
    if len(args) < 2:
        raise SystemExit(__doc__)
    new_dist, base_dist = args[0], args[1]
    data_dir = pathlib.Path(args[args.index("--data") + 1]).resolve() if "--data" in args else DATA
    out_path = pathlib.Path(args[args.index("--out") + 1]).resolve() if "--out" in args else HERE / "results.json"
    rounds = {"S": 9, "L": 7}
    if "--rounds-small" in args:
        rounds["S"] = int(args[args.index("--rounds-small") + 1])
    if "--rounds-large" in args:
        rounds["L"] = int(args[args.index("--rounds-large") + 1])

    manifest = json.loads((data_dir / "manifest.json").read_text())
    worker = NodeWorker(new_dist, base_dist)
    points = {}
    for name, entry in manifest.items():
        points[name] = np.fromfile(data_dir / entry["file"], dtype=np.float64).reshape(entry["shape"])
        worker.ask(cmd="load", name=name, file=str(data_dir / entry["file"]))

    results = {
        "started": datetime.now(timezone.utc).isoformat(timespec="seconds"),
        "system": {"platform": platform.platform(), "machine": platform.machine(), "ncpu": os.cpu_count()},
        "python": {"version": platform.python_version(), "gudhi": gudhi.__version__, "numpy": np.__version__,
                   "threads_env": {v: os.environ[v] for v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS",
                                                              "MKL_NUM_THREADS", "VECLIB_MAXIMUM_THREADS",
                                                              "NUMEXPR_NUM_THREADS")}},
        "node": {**{k: worker.hello[k] for k in ("node", "v8", "execArgv")},
                 "newDist": shown(worker.hello["newDist"], "<new dist>"),
                 "baseDist": shown(worker.hello["baseDist"], "<base dist>")},
        "inputs": manifest,
        "rounds": rounds,
        "cases": {},
    }

    for case in CASES:
        cid, x, r = case["id"], points[case["data"]], case["r"]
        load = [os.getloadavg()]
        times = {impl: [] for impl in IMPLS}
        cpu = {impl: [] for impl in IMPLS}
        warm = {}

        def run(impl, summary=False):
            if impl == "gudhi":
                ms, cpu_ms, out = run_gudhi(x, r)
                return ms, cpu_ms, out
            reply = worker.ask(cmd="run", impl=impl, data=case["data"], r=r, summary=summary)
            return reply["ms"], reply["cpu_ms"], reply

        for impl in IMPLS:
            ms, _, _ = run(impl)
            warm[impl] = [ms]
            if ms < 1000:
                warm[impl].append(run(impl)[0])
        for k in range(rounds[cid]):
            load.append(os.getloadavg())
            order = IMPLS if k % 2 == 0 else list(reversed(IMPLS))
            for impl in order:
                ms, cpu_ms, _ = run(impl)
                times[impl].append(ms)
                cpu[impl].append(cpu_ms)
            print(f"[{cid}] round {k + 1}/{rounds[cid]}: " +
                  ", ".join(f"{i} {times[i][-1]:.1f}" for i in IMPLS), file=sys.stderr)
        load.append(os.getloadavg())

        # agreement, outside the timer
        _, _, intervals = run("gudhi")
        theirs = triples_of_intervals(intervals)
        mine = triples_of_flat(run("new.cechPersistence", summary=True)[2]["pairs"])
        old = triples_of_flat(run("base.cechPersistence", summary=True)[2]["pairs"])
        full_new = triples_of_flat(worker.ask(cmd="fullCechDiagram", data=case["data"], r=r)["pairs"])
        flat_new = run("new.cechComplex", summary=True)[2]["simplices"]
        flat_base = run("base.cechComplex", summary=True)[2]["simplices"]
        extent = float(np.max(x.max(axis=0) - x.min(axis=0)))
        tol = 1e-13 * extent
        below3 = lambda t: [p for p in t if p[0] < 3]
        phantom = lambda p: math.isfinite(p[2]) and p[2] - p[1] <= 8 * ulp(p[2])
        old_phantoms = [p for p in below3(old) if phantom(p)]
        old_clean = [p for p in below3(old) if not phantom(p)]
        agreement = {
            "vs_gudhi": {"ours": per_dim(mine), "gudhi": per_dim(theirs), "bottleneck": bottleneck(mine, theirs, tol),
                         "tolerance": tol},
            "vs_base_below_dim3": {
                "ours": per_dim(below3(mine)), "base": per_dim(below3(old)),
                "base_ulp_length_classes": len(old_phantoms),
                "identical": below3(mine) == below3(old),
                "identical_without_base_ulp_classes": below3(mine) == old_clean,
                "bottleneck_without_base_ulp_classes": bottleneck(below3(mine), old_clean, tol),
                "base_dim3_classes": sum(1 for p in old if p[0] == 3),
            },
            "vs_full_cech_two_calls_below_dim3": {
                "full": per_dim(below3(full_new)),
                "identical": below3(mine) == below3(full_new),
                "full_dim3_classes": sum(1 for p in full_new if p[0] == 3),
            },
            "full_cech_simplices": {"new": flat_new, "base": flat_base},
        }
        results["cases"][cid] = {
            **case,
            "load": {"start": load[0], "end": load[-1], "max_1min": max(l[0] for l in load)},
            "warmup_ms": warm,
            "ms": {impl: summary(times[impl]) for impl in IMPLS},
            "cpu_over_wall": {impl: statistics.median(c / w for c, w in zip(cpu[impl], times[impl])) for impl in IMPLS},
            "agreement": agreement,
        }
        print(json.dumps({cid: {i: round(min(times[i]), 3) for i in IMPLS}}), file=sys.stderr)
        print(json.dumps(agreement), file=sys.stderr)

    worker.ask(cmd="quit")
    out_path.write_text(json.dumps(results, indent=1) + "\n")
    print(f"wrote {out_path}", file=sys.stderr)


if __name__ == "__main__":
    main()
