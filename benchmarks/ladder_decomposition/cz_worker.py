"""commutazzio's CL(4) decomposition, driven as a black box over a line protocol.

Requests (one JSON object per line on stdin):
    {"op": "decomp", "case": NAME, "dim": q, "prime": p}   CL(4) decomposition
    {"op": "ping"}
Responses (one JSON object per line on the protocol pipe, the original stdout):
    {"ok": true, "ms": WALL_MS, ..., "fzz_modules": []}
    or {"ok": false, "error": "...", "fzz_modules": []}

Only public API calls are used: SimplexTree.insert, CLFiltration,
CLInvariants.total_decomposition_computation, and the attributes of the
object it returns. The CLFiltration of every case is built once, outside the
timer; each timed call runs on a fresh CLInvariants (also built outside the
timer). The library prints progress; file descriptor 1 is pointed at
/dev/null so none of it reaches the protocol, and it costs the same in every
round.

No FZZ: fzzpy (commutazzio's wrapper of FZZ) is not installed in the venv
(install_commutazzio.sh fails if it is). After every request, before the
response is written, this worker checks that neither `fzzpy` nor `fzz` is in
sys.modules; if either is, it writes an error and exits with status 3, so no
result computed with FZZ loaded reaches the driver. `ping` also reports
whether either module can be found at all (`fzz_findable`).
"""

import importlib.util
import json
import os
import resource
import sys
import time

PROTO = os.fdopen(os.dup(1), "w", buffering=1)
_devnull = os.open(os.devnull, os.O_WRONLY)
os.dup2(_devnull, 1)

FZZ_MODULES = ("fzzpy", "fzz")


def fzz_loaded():
    """The FZZ modules present in sys.modules (must stay empty)."""
    return [m for m in FZZ_MODULES if m in sys.modules or any(k.startswith(m + ".") for k in sys.modules)]


assert not fzz_loaded(), "FZZ module loaded at start"
from commutazzio.compute import CLInvariants  # noqa: E402
from commutazzio.filtration import CLFiltration, SimplexTree  # noqa: E402

assert not fzz_loaded(), "FZZ module loaded by importing commutazzio"

DATA = sys.argv[1]
_cache = {}
_build_ms = {}


def cpu_ms():
    """CPU time of this process and its reaped children (user + system), ms.
    Read outside the wall-clock timer."""
    me = resource.getrusage(resource.RUSAGE_SELF)
    ch = resource.getrusage(resource.RUSAGE_CHILDREN)
    return 1000.0 * (me.ru_utime + me.ru_stime + ch.ru_utime + ch.ru_stime)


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


def decomp(name, dim, prime):
    n, clf = filtration(name)
    t0 = time.perf_counter_ns()
    inv = CLInvariants(clf)
    setup = (time.perf_counter_ns() - t0) / 1e6
    c0 = cpu_ms()
    t0 = time.perf_counter_ns()
    inv.total_decomposition_computation(dim=dim, prime=prime, output_message=False)
    ms = (time.perf_counter_ns() - t0) / 1e6
    cpu = cpu_ms() - c0
    d = inv.decompositions_all[-1]
    mult = d.to_dict(skip_zero=True, verbose=False)["mult"]
    return {"ms": ms, "cpu_ms": cpu, "setup_ms": setup, "build_ms": _build_ms[name], "n": n,
            "mult": {k: int(v) for k, v in mult.items()}, "prime": int(d.prime)}


def main():
    for line in sys.stdin:
        line = line.strip()
        if not line:
            continue
        req = json.loads(line)
        try:
            if req["op"] == "ping":
                out = {"pid": os.getpid(),
                       "fzz_findable": [m for m in FZZ_MODULES if importlib.util.find_spec(m) is not None]}
            elif req["op"] == "decomp":
                out = decomp(req["case"], req.get("dim", 1), req.get("prime", 2))
            else:
                raise ValueError(f"unknown op {req['op']}")
            out["ok"] = True
        except Exception as e:  # report (type and message only) and keep serving
            out = {"ok": False, "error": f"{type(e).__name__}: {e}"}
        loaded = fzz_loaded()
        out["fzz_modules"] = loaded
        if loaded:
            PROTO.write(json.dumps({"ok": False, "error": f"FZZ module loaded: {loaded}", "fzz_modules": loaded}) + "\n")
            PROTO.flush()
            sys.exit(3)
        PROTO.write(json.dumps(out) + "\n")


if __name__ == "__main__":
    main()
