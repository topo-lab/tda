#!/usr/bin/env python3
"""Python side of the same-input comparison. Single-threaded: the thread
environment variables are set before numpy loads.

    python benchmarks/rust_core/bench_py.py [case-regex]

Protocol: per case, every library runs 2 unmeasured warmups, then 9 measured
rounds with the libraries interleaved round-robin (order alternating); a
library slower than 1 s per call is capped at 3 measured runs (2 if slower
than 5 s). Records min and median wall-clock ms and a diagram summary
(pairs per dimension, total finite persistence) to cross-check the outputs.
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


def summary(pairs, maxdim):
    out = {}
    for d in range(maxdim + 1):
        fin = [(b, e) for (dd, b, e) in pairs if dd == d and np.isfinite(e) and e > b]
        ess = sum(1 for (dd, b, e) in pairs if dd == d and not np.isfinite(e))
        out[str(d)] = {"finite": len(fin), "essential": ess, "total_persistence": float(sum(e - b for b, e in fin))}
    return out


def gudhi_ripspers(pts, thr, maxdim):
    dg = RipsPersistence(homology_dimensions=list(range(maxdim + 1)), threshold=thr, homology_coeff_field=2, n_jobs=1).fit_transform([pts])[0]
    return summary([(d, b, e) for d in range(maxdim + 1) for b, e in dg[d]], maxdim)


def gudhi_rips_tree(pts, thr, maxdim):
    st = gudhi.RipsComplex(points=pts, max_edge_length=thr).create_simplex_tree(max_dimension=maxdim + 1)
    st.compute_persistence(homology_coeff_field=2, persistence_dim_max=True)
    return summary([(d, b, e) for d in range(maxdim + 1) for b, e in st.persistence_intervals_in_dimension(d)], maxdim)


def ripser_py(pts, thr, maxdim):
    dg = ripser.ripser(pts, maxdim=maxdim, thresh=thr)["dgms"]
    return summary([(d, b, e) for d in range(maxdim + 1) for b, e in dg[d]], maxdim)


def gudhi_cub(img, vertices=False):
    cc = gudhi.CubicalComplex(vertices=img) if vertices else gudhi.CubicalComplex(top_dimensional_cells=img)
    cc.compute_persistence(homology_coeff_field=2)
    k = img.ndim
    return summary([(d, b, e) for d in range(k) for b, e in cc.persistence_intervals_in_dimension(d)], k - 1)


def cubicalripser(module, img):
    # cripser.computePH: V-construction (values on vertices).
    # tcripser.computePH: T-construction (values on top cells).
    ph = module.computePH(img, maxdim=img.ndim - 1)
    return summary([(int(r[0]), r[1], r[2] if r[2] < 1e300 else np.inf) for r in ph], img.ndim - 1)


def interleaved(variants):
    """variants: list of (label, fn). Returns {label: record}."""
    res = {}
    for label, fn in variants:
        t0 = time.perf_counter()
        r = fn()
        res[label] = {"first_ms": (time.perf_counter() - t0) * 1e3, "result": r, "times": []}
    for label, fn in variants:
        if res[label]["first_ms"] < 1000:
            fn()  # second warmup
    def cap(v):
        return 2 if v["first_ms"] > 5000 else 3 if v["first_ms"] > 1000 else 9
    for i in range(9):
        order = variants if i % 2 == 0 else variants[::-1]
        for label, fn in order:
            if len(res[label]["times"]) >= cap(res[label]):
                continue
            t0 = time.perf_counter()
            fn()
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
        v = [("GUDHI RipsPersistence", lambda: gudhi_ripspers(pts, thr, maxdim)), ("ripser.py", lambda: ripser_py(pts, thr, maxdim))]
        if key != "rips2d_circle800_inf":
            v.append(("GUDHI RipsComplex + simplex tree", lambda: gudhi_rips_tree(pts, thr, maxdim)))
        return v
    CASES.append((key, mk))
for key, name in [("cubical_256", "cubical_256"), ("cubical_1024", "cubical_1024"), ("volume_64_noise", "volume_64_noise"), ("volume_64_smooth", "volume_64_smooth")]:
    def mk(name=name):
        img = load(name)
        return [
            ("GUDHI CubicalComplex (T)", lambda: gudhi_cub(img)),
            ("GUDHI CubicalComplex (V)", lambda: gudhi_cub(img, vertices=True)),
            ("CubicalRipser T (tcripser)", lambda: cubicalripser(tcripser, img)),
            ("CubicalRipser V (cripser)", lambda: cubicalripser(cripser, img)),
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
