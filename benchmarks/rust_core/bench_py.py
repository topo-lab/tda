#!/usr/bin/env python3
"""Python side of the same-input comparison. Single-threaded: the thread
environment variables are set before numpy loads.

    python benchmarks/rust_core/bench_py.py [case-regex]

Protocol: per case, every library runs 2 unmeasured warmups, then 9 measured
rounds with the libraries interleaved round-robin (order alternating); a
library slower than 1 s per call is capped at 3 measured runs (2 if slower
than 5 s). Only the library call is timed, returning the library's own
result (numpy arrays). The diagram summary used to cross-check the outputs
(pairs per dimension, total finite persistence) is computed once, outside
the timer, from the first warmup's output.
"""
import os

for v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "VECLIB_MAXIMUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ[v] = "1"
import json
import pathlib
import platform
import re
import statistics
import sys
import time

import numpy as np
import gudhi
import ripser
import cripser
import tcripser
from gudhi.sklearn import RipsPersistence

D = pathlib.Path(__file__).resolve().parent / "data"
MAN = json.loads((D / "manifest.json").read_text())


def load(name):
    return np.fromfile(D / f"{name}.bin", dtype=np.float64).reshape(MAN[name]["shape"])


# ---- Library calls. Each returns the library's own result (numpy arrays);
# only these calls are timed.

def gudhi_ripspers(pts, thr, maxdim):
    return RipsPersistence(homology_dimensions=list(range(maxdim + 1)), threshold=thr, homology_coeff_field=2, n_jobs=1).fit_transform([pts])[0]


def gudhi_rips_tree(pts, thr, maxdim):
    st = gudhi.RipsComplex(points=pts, max_edge_length=thr).create_simplex_tree(max_dimension=maxdim + 1)
    st.compute_persistence(homology_coeff_field=2, persistence_dim_max=True)
    return [st.persistence_intervals_in_dimension(d) for d in range(maxdim + 1)]


def ripser_py(pts, thr, maxdim):
    return ripser.ripser(pts, maxdim=maxdim, thresh=thr)["dgms"]


def gudhi_cub(img, vertices=False):
    cc = gudhi.CubicalComplex(vertices=img) if vertices else gudhi.CubicalComplex(top_dimensional_cells=img)
    cc.compute_persistence(homology_coeff_field=2)
    return [cc.persistence_intervals_in_dimension(d) for d in range(img.ndim)]


def cubicalripser(module, img):
    # cripser.computePH: V-construction (values on vertices).
    # tcripser.computePH: T-construction (values on top cells).
    return module.computePH(img, maxdim=img.ndim - 1)


# ---- Diagram summaries for the agreement check: computed once per
# library and case, from a warmup run's output, outside the timer.

def summary_from_dims(dgms, maxdim):
    out = {}
    for d in range(maxdim + 1):
        a = np.asarray(dgms[d], dtype=float).reshape(-1, 2) if d < len(dgms) else np.empty((0, 2))
        b, e = a[:, 0], a[:, 1]
        fin = np.isfinite(e) & (e > b)
        out[str(d)] = {"finite": int(fin.sum()), "essential": int((~np.isfinite(e)).sum()), "total_persistence": float((e[fin] - b[fin]).sum())}
    return out


def summary_from_rows(ph, maxdim):
    ph = np.asarray(ph, dtype=float)
    death = np.where(ph[:, 2] >= 1e300, np.inf, ph[:, 2])
    return summary_from_dims([np.stack([ph[ph[:, 0] == d, 1], death[ph[:, 0] == d]], axis=1) for d in range(maxdim + 1)], maxdim)


def interleaved(variants):
    """variants: list of (label, call, summarize). Only call() is timed; the
    summary is taken once from the first (warmup) call's output."""
    res = {}
    for label, call, summarize in variants:
        t0 = time.perf_counter()
        out = call()
        first = (time.perf_counter() - t0) * 1e3
        res[label] = {"first_ms": first, "result": summarize(out), "times": []}
        del out
    for label, call, _ in variants:
        if res[label]["first_ms"] < 1000:
            call()  # second warmup
    def cap(v):
        return 2 if v["first_ms"] > 5000 else 3 if v["first_ms"] > 1000 else 9
    for i in range(9):
        order = variants if i % 2 == 0 else variants[::-1]
        for label, call, _ in order:
            if len(res[label]["times"]) >= cap(res[label]):
                continue
            t0 = time.perf_counter()
            call()
            res[label]["times"].append((time.perf_counter() - t0) * 1e3)
    for v in res.values():
        ts = v.pop("times")
        v.update(min_ms=min(ts), median_ms=statistics.median(ts), runs=len(ts))
    return res


CASES = []
for key, name, thr, maxdim in [
    ("rips2d_200_inf", "rips2d_200", np.inf, 1),
    ("rips2d_1000_t015", "rips2d_1000", 0.15, 1),
    ("rips3d_sphere500_t05_H2", "sphere3d_500", 0.5, 2),
    ("rips2d_circle800_inf", "circle2d_800", np.inf, 1),
]:
    def mk(name=name, thr=thr, maxdim=maxdim, key=key):
        pts = load(name)
        dims = lambda out: summary_from_dims(out, maxdim)
        v = [
            ("GUDHI RipsPersistence", lambda: gudhi_ripspers(pts, thr, maxdim), dims),
            ("ripser.py", lambda: ripser_py(pts, thr, maxdim), dims),
        ]
        if key != "rips2d_circle800_inf":
            v.append(("GUDHI RipsComplex + simplex tree", lambda: gudhi_rips_tree(pts, thr, maxdim), dims))
        return v
    CASES.append((key, mk))
for key, name in [("cubical_256", "cubical_256"), ("cubical_1024", "cubical_1024"), ("volume_64_noise", "volume_64_noise"), ("volume_64_smooth", "volume_64_smooth")]:
    def mk(name=name):
        img = load(name)
        top = img.ndim - 1
        return [
            ("GUDHI CubicalComplex (T)", lambda: gudhi_cub(img), lambda out: summary_from_dims(out, top)),
            ("GUDHI CubicalComplex (V)", lambda: gudhi_cub(img, vertices=True), lambda out: summary_from_dims(out, top)),
            ("CubicalRipser T (tcripser)", lambda: cubicalripser(tcripser, img), lambda out: summary_from_rows(out, top)),
            ("CubicalRipser V (cripser)", lambda: cubicalripser(cripser, img), lambda out: summary_from_rows(out, top)),
        ]
    CASES.append((key, mk))

pat = re.compile(sys.argv[1]) if len(sys.argv) > 1 else None
R = {
    "platform": platform.platform(),
    "python": sys.version.split()[0],
    "versions": {"gudhi": gudhi.__version__, "ripser": ripser.__version__, "cripser": getattr(cripser, "__version__", "0.0.34"), "numpy": np.__version__},
    "results": {},
}
outp = pathlib.Path(__file__).resolve().parent / "results_py.json"
if outp.exists() and pat:
    R["results"] = json.loads(outp.read_text()).get("results", {})
for key, mk in CASES:
    if pat and not pat.search(key):
        continue
    R["results"][key] = interleaved(mk())
    for label, rec in R["results"][key].items():
        print(f"{key:28s} {label:52s} min {rec['min_ms']:9.2f}  med {rec['median_ms']:9.2f}  runs {rec['runs']}", flush=True)
    outp.write_text(json.dumps(R, indent=1))
print("done")
