"""commutazzio, driven as a black box over a line protocol.

Requests (one JSON object per line on stdin):
    {"op": "approx", "case": NAME, "dim": q}           connected persistence diagram
    {"op": "decomp", "case": NAME, "dim": q, "prime": p}   CL(4) decomposition
    {"op": "ping"}
Responses (one JSON object per line on the protocol pipe, the original stdout):
    {"ok": true, "ms": WALL_MS, ...outputs} or {"ok": false, "error": "..."}

Only public API calls are used: SimplexTree.insert, CLFiltration,
CLInvariants.cPD_computation, CLInvariants.total_decomposition_computation,
and the attributes of the objects they return. The CLFiltration of every case
is built once, outside the timer; each timed call runs on a fresh
CLInvariants (also built outside the timer). The library prints progress from
Python and from fzzpy's C++ code; file descriptor 1 is pointed at /dev/null so
none of that reaches the protocol, and it costs the same in every round.
"""

import json
import os
import resource
import sys
import time
import traceback

PROTO = os.fdopen(os.dup(1), "w", buffering=1)
_devnull = os.open(os.devnull, os.O_WRONLY)
os.dup2(_devnull, 1)

from commutazzio.compute import CLInvariants  # noqa: E402
from commutazzio.filtration import CLFiltration, SimplexTree  # noqa: E402

DATA = sys.argv[1]
_cache = {}


def cpu_ms():
    """CPU time of this process and its reaped children (user + system), ms.
    Read outside the wall-clock timer."""
    me = resource.getrusage(resource.RUSAGE_SELF)
    ch = resource.getrusage(resource.RUSAGE_CHILDREN)
    return 1000.0 * (me.ru_utime + me.ru_stime + ch.ru_utime + ch.ru_stime)


_build_ms = {}


def filtration(name):
    """The case as a CLFiltration, built once per case (timed separately as
    `build_ms`, never inside `ms`)."""
    if name not in _cache:
        with open(os.path.join(DATA, f"{name}.json")) as fh:
            case = json.load(fh)
        t0 = time.perf_counter_ns()
        up, lo = SimplexTree(), SimplexTree()
        for s, u, l in zip(case["simplices"], case["upper"], case["lower"]):
            if u:
                up.insert(s, u)
            if l:
                lo.insert(s, l)
        _cache[name] = (case["n"], CLFiltration(upper=up, lower=lo, ladder_length=case["n"]))
        _build_ms[name] = (time.perf_counter_ns() - t0) / 1e6
    return _cache[name]


def invariants(clf):
    """A fresh CLInvariants, outside the timer; its construction time is
    reported as `setup_ms`."""
    t0 = time.perf_counter_ns()
    inv = CLInvariants(clf)
    return inv, (time.perf_counter_ns() - t0) / 1e6


def approx(name, dim):
    n, clf = filtration(name)
    inv, setup = invariants(clf)
    c0 = cpu_ms()
    t0 = time.perf_counter_ns()
    inv.cPD_computation(homology_dim=dim)
    ms = (time.perf_counter_ns() - t0) / 1e6
    cpu = cpu_ms() - c0
    c = inv.cPDs[-1]
    # Raw keys, as the library stores them: a pair of (b, d) pairs on 0-based
    # columns, (n, -1) for a row the interval does not meet. Which pair is which
    # row is settled by the comparison driver, not assumed here.
    delta = [[list(a), list(b), int(v)] for (a, b), v in c.delt_ss.items()]
    dotdec = {k: int(v) for k, v in c.dotdec.items()}
    dec = {k: int(v) for k, v in c.dec.items()}
    dots = c.dots.to_dict(orient="records") if hasattr(c.dots, "to_dict") else []
    lines = c.lines.to_dict(orient="records") if hasattr(c.lines, "to_dict") else []
    for rows in (dots, lines):
        for r in rows:
            for k, v in r.items():
                if hasattr(v, "item"):
                    r[k] = v.item()
    return {"ms": ms, "cpu_ms": cpu, "setup_ms": setup, "build_ms": _build_ms[name], "n": n, "delta": delta, "dotdec": dotdec, "dec": dec, "dots": dots, "lines": lines}


def decomp(name, dim, prime):
    n, clf = filtration(name)
    inv, setup = invariants(clf)
    c0 = cpu_ms()
    t0 = time.perf_counter_ns()
    inv.total_decomposition_computation(dim=dim, prime=prime, output_message=False)
    ms = (time.perf_counter_ns() - t0) / 1e6
    cpu = cpu_ms() - c0
    d = inv.decompositions_all[-1]
    mult = d.to_dict(skip_zero=True, verbose=False)["mult"]
    return {"ms": ms, "cpu_ms": cpu, "setup_ms": setup, "build_ms": _build_ms[name], "n": n, "mult": {k: int(v) for k, v in mult.items()}, "prime": int(d.prime)}


def main():
    for line in sys.stdin:
        line = line.strip()
        if not line:
            continue
        req = json.loads(line)
        try:
            if req["op"] == "ping":
                out = {"pid": os.getpid()}
            elif req["op"] == "approx":
                out = approx(req["case"], req.get("dim", 1))
            elif req["op"] == "decomp":
                out = decomp(req["case"], req.get("dim", 1), req.get("prime", 2))
            else:
                raise ValueError(f"unknown op {req['op']}")
            out["ok"] = True
        except Exception as e:  # report and keep serving
            out = {"ok": False, "error": f"{type(e).__name__}: {e}", "trace": traceback.format_exc()[-1500:]}
        PROTO.write(json.dumps(out) + "\n")


if __name__ == "__main__":
    main()
