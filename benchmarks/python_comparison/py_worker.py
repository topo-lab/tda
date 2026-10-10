#!/usr/bin/env python3
"""Python side of the comparison: a persistent worker driven by run_bench.py.

Protocol: one JSON request per line on stdin, one JSON reply per line on the
original stdout (library prints are redirected to stderr). Requests:

    {"cmd": "hello"}
    {"cmd": "setup", "group": id, "impls": [{"id", "data", "params"}]}
    {"cmd": "run", "impl": id, "keep": bool}      -> {"ms", "cpu_ms"}
    {"cmd": "summarize", "impl": id, "out": dir}   -> {"summary"}
    {"cmd": "teardown"}

Timing rule: `run` times exactly the zero-argument callable built by the
implementation's `prepare`, which holds only library calls and the objects the
library itself returns (NumPy arrays, lists, SimplexTree, ...). Inputs are
loaded and converted in `prepare`; summaries for the agreement check are
computed in `summarize`. Both are outside the timer. A full gc.collect() runs
before every timed call, also outside the timer.
"""
import os

for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS",
           "VECLIB_MAXIMUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ[_v] = "1"

import sys

PROTO = os.fdopen(os.dup(1), "w", buffering=1)
os.dup2(2, 1)
sys.stdout = sys.stderr

import gc
import json
import math
import pathlib
import platform
import subprocess
import tempfile
import time
import traceback
import warnings

import numpy as np

warnings.filterwarnings("ignore")

HERE = pathlib.Path(__file__).resolve().parent
DATA = HERE / "data"
MAN = json.loads((DATA / "manifest.json").read_text())
# The geoo89/rhomboidtiling CLI built by scripts/prepare_rhomboid_oracle.py (the k-fold rows).
RHOMBOID = os.environ.get("RHOMBOID_ORACLE")


def load(name):
    m = MAN["datasets"][name]
    return np.fromfile(DATA / m["file"], dtype=m["dtype"]).reshape(m["shape"])


# ---------------------------------------------------------------------------
# summaries (outside the timer)
# ---------------------------------------------------------------------------

def write_rows(out, impl, tag, rows):
    rows = np.ascontiguousarray(rows, dtype=np.float64)
    path = pathlib.Path(out) / f"py__{impl.replace('/', '_')}__{tag}.bin"
    rows.tofile(path)
    return {"file": str(path), "shape": list(rows.shape)}


def diagram_rows(per_dim):
    """per_dim: list over dimension of (k x 2) arrays -> rows [dim, birth, death]."""
    rows = [np.column_stack([np.full(len(a), d, dtype=np.float64), np.asarray(a, dtype=np.float64).reshape(-1, 2)])
            for d, a in enumerate(per_dim) if len(a)]
    return np.vstack(rows) if rows else np.zeros((0, 3))


def diagram_summary(out, impl, rows, tag="diagram"):
    rows = np.asarray(rows, dtype=np.float64).reshape(-1, 3)
    return {"kind": "diagram", **write_rows(out, impl, tag, rows)}


def complex_rows(out, impl, rows, tag="complex"):
    """rows: n x 6 [dim, v0, v1, v2, v3 (sorted, -1 padded), filtration], sorted by (dim, vertices, value)."""
    rows = np.asarray(rows, dtype=np.float64).reshape(-1, 6)
    rows = rows[np.lexsort((rows[:, 5], rows[:, 4], rows[:, 3], rows[:, 2], rows[:, 1], rows[:, 0]))]
    return {"kind": "complex", **write_rows(out, impl, tag, rows)}


def complex_summary(out, impl, dims, filts, tag="complex"):
    """Cells without vertex labels (cubical): compared by value only."""
    n = len(filts)
    rows = np.full((n, 6), -1.0)
    rows[:, 0] = dims
    rows[:, 5] = filts
    return complex_rows(out, impl, rows, tag)


def filtration_list_summary(out, impl, fl, tag="complex"):
    rows = np.full((len(fl), 6), -1.0)
    for i, (s, f) in enumerate(fl):
        rows[i, 0] = len(s) - 1
        rows[i, 1:1 + len(s)] = sorted(s)
        rows[i, 5] = f
    return complex_rows(out, impl, rows, tag)


# ---------------------------------------------------------------------------
# implementations: id -> factory(id, data, params) returning (fn, summarize):
# fn() is what gets timed; summarize(result, out_dir) reads its result afterwards
# ---------------------------------------------------------------------------

def filtration_of(st):
    """All simplices with their filtration values, as GUDHI returns them.

    The tree must stay referenced while get_filtration() is consumed: GUDHI
    3.12's iterator does not keep its SimplexTree alive, so
    list(RipsComplex(...).create_simplex_tree(...).get_filtration()) reads a
    freed tree and crashes (SIGSEGV, reproduced). `st` is that reference.
    """
    out = list(st.get_filtration())
    del st
    return out


IMPLS = {}


def impl(*ids):
    def deco(f):
        for i in ids:
            IMPLS[i] = f
        return f
    return deco


PACKAGES = ("gudhi", "ripser", "persim", "cripser", "POT", "dionysus", "homcloud", "PuLP", "scipy", "scikit-learn")


def versions():
    import importlib.metadata as md
    v = {"python": platform.python_version(), "numpy": np.__version__}
    for p in PACKAGES:
        try:
            v[p] = md.version(p)
        except Exception:
            v[p] = None
    return v


# GUDHI's wheel metadata states no licence field. Its LICENSE file is MIT, and
# the module headers of the CGAL-based modules used here say GPL v3:
# bottleneck.py (bottleneck_distance), delaunay_complex.py (AlphaComplex,
# DelaunayCechComplex) and euclidean_witness_complex.py.
LICENCE_OVERRIDES = {"gudhi": "MIT (wheel LICENSE); GPL v3 per module header for bottleneck_distance, "
                              "AlphaComplex/DelaunayCechComplex and EuclideanWitnessComplex"}


def licences():
    """Licence of each package as its metadata states it: SPDX expression, then
    classifiers, then the first line of the License field."""
    import importlib.metadata as md
    out = {}
    for p in ("numpy",) + PACKAGES:
        try:
            m = md.metadata(p)
        except Exception:
            continue
        lic = m.get("License-Expression") or ""
        if not lic:
            cls = [c.split("::")[-1].strip() for c in m.get_all("Classifier") or [] if c.startswith("License ::")]
            lic = ", ".join(cls)
        if not lic:
            text = (m.get("License") or "").strip()
            if text.startswith("GNU GENERAL PUBLIC LICENSE") and "Version 3" in text[:200]:
                lic = "GPL-3.0 (full text in metadata)"
            elif text and len(text.splitlines()[0]) < 60:
                lic = text.splitlines()[0]
        out[p] = LICENCE_OVERRIDES.get(p) or lic or "not stated in metadata"
    return out


# --- GUDHI Rips (simplex tree) ---------------------------------------------

@impl("gudhi.rips.filtration", "gudhi.rips.tree", "gudhi.rips.persistence", "gudhi.rips.filtration+persistence",
      "gudhi.rips_dm.filtration")
def _gudhi_rips(iid, data, p):
    import gudhi
    msd = p["maxSimplexDim"]
    if "points" in data:
        X = load(data["points"])
        make = lambda: gudhi.RipsComplex(points=X, max_edge_length=p["thr"])
    else:
        D = load(data["dm"])
        make = lambda: gudhi.RipsComplex(distance_matrix=D, max_edge_length=p["thr"])
    kind = iid.split(".", 2)[2]

    def persist(st):
        st.compute_persistence(homology_coeff_field=p["coeff"], persistence_dim_max=True)
        return [st.persistence_intervals_in_dimension(d) for d in range(msd + 1)]

    if kind == "filtration":
        fn = lambda: filtration_of(make().create_simplex_tree(max_dimension=msd))
    elif kind == "tree":
        fn = lambda: make().create_simplex_tree(max_dimension=msd)
    elif kind == "persistence":
        fn = lambda: persist(make().create_simplex_tree(max_dimension=msd))
    else:
        def fn():
            st = make().create_simplex_tree(max_dimension=msd)
            fl = list(st.get_filtration())
            return fl, persist(st)

    def summarize(res, out):
        if kind == "filtration":
            return filtration_list_summary(out, iid, res)
        if kind == "tree":
            return filtration_list_summary(out, iid, list(res.get_filtration()))
        if kind == "persistence":
            return diagram_summary(out, iid, diagram_rows(res))
        return {"kind": "complex+diagram", "complex": filtration_list_summary(out, iid, res[0]),
                "diagram": diagram_summary(out, iid, diagram_rows(res[1]))}
    return fn, summarize


# --- Ripser-type persistence --------------------------------------------------

@impl("ripser.points", "ripser.points.cocycles", "ripser.dm", "ripser.dm.cocycles")
def _ripser(iid, data, p):
    import ripser
    md = p["maxDim"]
    cocycles = iid.endswith("cocycles")
    # A threshold is passed only when the group has one: complete Rips passes
    # none, so that every side cuts at the enclosing radius on its own.
    kw = {"thresh": p["thr"]} if "thr" in p else {}
    if iid.startswith("ripser.points"):
        X = load(data["points"])
        fn = lambda: ripser.ripser(X, maxdim=md, coeff=p["coeff"], do_cocycles=cocycles, **kw)
    else:
        D = load(data["dm"])
        fn = lambda: ripser.ripser(D, maxdim=md, coeff=p["coeff"], distance_matrix=True, do_cocycles=cocycles, **kw)

    def summarize(res, out):
        s = diagram_summary(out, iid, diagram_rows(res["dgms"]))
        if cocycles:
            s["representatives"] = [len(c) for c in res["cocycles"]]
        return s
    return fn, summarize


@impl("gudhi.ripspers.points", "gudhi.ripspers.dm")
def _gudhi_ripspers(iid, data, p):
    from gudhi.sklearn import RipsPersistence
    md = p["maxDim"]
    kw = {"threshold": p["thr"]} if "thr" in p else {}
    if iid.endswith("points"):
        X = load(data["points"])
        fn = lambda: RipsPersistence(homology_dimensions=list(range(md + 1)), homology_coeff_field=p["coeff"],
                                     n_jobs=1, **kw).fit_transform([X])
    else:
        D = load(data["dm"])
        fn = lambda: RipsPersistence(homology_dimensions=list(range(md + 1)), input_type="full distance matrix",
                                     homology_coeff_field=p["coeff"], n_jobs=1, **kw).fit_transform([D])
    return fn, lambda res, out: diagram_summary(out, iid, diagram_rows(res[0]))


# --- alpha ---------------------------------------------------------------------

@impl(*[f"gudhi.alpha.{prec}.{k}" for prec in ("fast", "safe")
        for k in ("filtration", "tree", "persistence", "filtration+persistence")])
def _gudhi_alpha(iid, data, p):
    import gudhi
    _, _, prec, kind = iid.split(".", 3)
    X = load(data["points"])
    make = lambda: gudhi.AlphaComplex(points=X, precision=prec).create_simplex_tree()

    def persist(st):
        st.compute_persistence(homology_coeff_field=p["coeff"], persistence_dim_max=True)
        return [st.persistence_intervals_in_dimension(d) for d in range(4)]

    if kind == "filtration":
        fn = lambda: filtration_of(make())
    elif kind == "tree":
        fn = make
    elif kind == "persistence":
        fn = lambda: persist(make())
    else:
        def fn():
            st = make()
            fl = list(st.get_filtration())
            return fl, persist(st)

    def summarize(res, out):
        if kind == "filtration":
            return filtration_list_summary(out, iid, res)
        if kind == "tree":
            return filtration_list_summary(out, iid, list(res.get_filtration()))
        if kind == "persistence":
            return diagram_summary(out, iid, diagram_rows(res))
        return {"kind": "complex+diagram", "complex": filtration_list_summary(out, iid, res[0]),
                "diagram": diagram_summary(out, iid, diagram_rows(res[1]))}
    return fn, summarize


# --- Delaunay-Cech -------------------------------------------------------------

@impl("gudhi.dcech.filtration", "gudhi.dcech.tree", "gudhi.dcech.persistence")
def _gudhi_dcech(iid, data, p):
    import gudhi
    kind = iid.split(".")[2]
    X = load(data["points"])
    r = p["maxRadius"]
    make = lambda: gudhi.DelaunayCechComplex(points=X, precision="fast").create_simplex_tree(
        max_alpha_square=r * r, output_squared_values=False)

    def persist(st):
        st.compute_persistence(homology_coeff_field=p["coeff"], persistence_dim_max=True)
        return [st.persistence_intervals_in_dimension(d) for d in range(4)]

    fn = {"filtration": lambda: filtration_of(make()), "tree": make,
          "persistence": lambda: persist(make())}[kind]

    def summarize(res, out):
        if kind == "filtration":
            return filtration_list_summary(out, iid, res)
        if kind == "tree":
            return filtration_list_summary(out, iid, list(res.get_filtration()))
        return diagram_summary(out, iid, diagram_rows(res))
    return fn, summarize


# --- witness -------------------------------------------------------------------

@impl("gudhi.witness.filtration")
def _gudhi_witness(iid, data, p):
    import gudhi
    X = load(data["points"])

    def fn():
        lm = gudhi.subsampling.choose_n_farthest_points(points=X, nb_points=p["landmarks"], starting_point=0)
        st = gudhi.EuclideanWitnessComplex(landmarks=lm, witnesses=X).create_simplex_tree(
            max_alpha_square=p["maxAlphaSquare"], limit_dimension=p["maxSimplexDim"])
        return list(st.get_filtration())
    return fn, lambda res, out: filtration_list_summary(out, iid, res)


# --- persistence of a given complex ---------------------------------------------

def _complex_by_dim(name):
    verts = load(f"{name}_vertices")
    offs = load(f"{name}_offsets").astype(np.int64)
    filts = load(f"{name}_filtrations")
    sizes = np.diff(offs)
    by_dim = []
    for k in range(1, int(sizes.max()) + 1):
        idx = np.nonzero(sizes == k)[0]
        starts = offs[idx]
        V = np.stack([verts[starts + j] for j in range(k)], 0).astype(np.int32)
        by_dim.append((np.ascontiguousarray(V), np.ascontiguousarray(filts[idx])))
    return by_dim


@impl("gudhi.st.persistence", "gudhi.st.betti", "gudhi.st.betticurve")
def _gudhi_st(iid, data, p):
    import gudhi
    from gudhi.representations import BettiCurve
    by_dim = _complex_by_dim(data["complex"])
    kind = iid.split(".")[2]
    coeff = p["coeff"]

    if kind == "persistence":
        def fn():
            st = gudhi.SimplexTree()
            for V, F in by_dim:
                st.insert_batch(V, F)
            st.compute_persistence(homology_coeff_field=coeff, persistence_dim_max=True)
            return [st.persistence_intervals_in_dimension(d) for d in range(len(by_dim))]
        return fn, lambda res, out: diagram_summary(out, iid, diagram_rows(res))

    if kind == "betti":
        f = p["value"]

        def fn():
            st = gudhi.SimplexTree()
            for V, F in by_dim:
                m = F <= f
                st.insert_batch(V[:, m], F[m])
            st.compute_persistence(homology_coeff_field=coeff, persistence_dim_max=True)
            return st.betti_numbers()
        return fn, lambda res, out: {"kind": "ints", "values": [int(x) for x in res]}

    grid = load(data["grid"])

    def fn():
        st = gudhi.SimplexTree()
        for V, F in by_dim:
            st.insert_batch(V, F)
        st.compute_persistence(homology_coeff_field=coeff, persistence_dim_max=True)
        return [BettiCurve(predefined_grid=grid).fit_transform([st.persistence_intervals_in_dimension(d)])[0]
                for d in range(st.dimension() + 1)]

    def summarize(res, out):
        arr = np.stack(res, 1)  # grid x dims, like ours (one Betti vector per grid value)
        return {"kind": "array", **write_rows(out, iid, "array", arr)}
    return fn, summarize


# --- representations ---------------------------------------------------------------

@impl("gudhi.landscape", "persim.landscape")
def _landscape(iid, data, p):
    dgm = np.ascontiguousarray(load(data["diagram"])[:, 1:3])
    grid = load(data["grid"])
    a, b = float(grid[0]), float(grid[-1])
    level = p["level"]
    if iid == "gudhi.landscape":
        from gudhi.representations import Landscape
        fn = lambda: Landscape(num_landscapes=level, resolution=len(grid), sample_range=[a, b]).fit_transform([dgm])

        def summarize(res, out):
            vals = res[0].reshape(level, len(grid))[level - 1]
            return {"kind": "array", **write_rows(out, iid, "array", vals)}
    else:
        from persim.landscapes import PersLandscapeApprox
        fn = lambda: PersLandscapeApprox(start=a, stop=b, num_steps=len(grid), dgms=[dgm], hom_deg=0)

        def summarize(res, out):
            vals = res.values[level - 1] if len(res.values) >= level else np.zeros(len(grid))
            return {"kind": "array", **write_rows(out, iid, "array", np.asarray(vals, dtype=np.float64))}
    return fn, summarize


@impl("gudhi.image", "persim.image")
def _image(iid, data, p):
    dgm = np.ascontiguousarray(load(data["diagram"])[:, 1:3])
    W, H = p["resolution"]
    bmin, bmax, pmin, pmax = p["bounds"]
    s, wp = p["sigma"], p["weightPower"]
    dx, dy = (bmax - bmin) / W, (pmax - pmin) / H
    if iid == "gudhi.image":
        from gudhi.representations import PersistenceImage
        rng_ = [bmin + dx / 2, bmax - dx / 2, pmin + dy / 2, pmax - dy / 2]
        fn = lambda: PersistenceImage(bandwidth=s, weight=lambda x: x[1] ** wp, resolution=[W, H],
                                      im_range=rng_).fit_transform([dgm])
        return fn, lambda res, out: {"kind": "array", **write_rows(out, iid, "array", res[0])}
    from persim import PersistenceImager
    assert abs(dx - dy) < 1e-15, "persim needs square pixels"

    def fn():
        pim = PersistenceImager(birth_range=(bmin, bmax), pers_range=(pmin, pmax), pixel_size=dx,
                                weight="persistence", weight_params={"n": wp},
                                kernel="gaussian", kernel_params={"sigma": [[s * s, 0.0], [0.0, s * s]]})
        return pim, pim.transform(dgm, skew=True)

    def summarize(res, out):
        pim, img = res
        # persim indexes [birth pixel, persistence pixel]; ours and GUDHI's flat image is [pers][birth].
        return {"kind": "array", "persim_shape": list(img.shape), **write_rows(out, iid, "array", np.asarray(img).T)}
    return fn, summarize


# --- distances ----------------------------------------------------------------------

@impl("gudhi.bottleneck", "hera.bottleneck", "persim.bottleneck",
      "gudhi.bottleneck.dim1", "hera.bottleneck.dim1", "persim.bottleneck.dim1",
      "hera.wasserstein", "pot.wasserstein", "hera.wasserstein.dim1", "pot.wasserstein.dim1",
      "hera.wasserstein.tight", "hera.wasserstein.tight.dim1")
def _distances(iid, data, p):
    import gudhi
    import gudhi.hera
    A, B = load(data["a"]), load(data["b"])
    if iid.endswith(".dim1"):
        A, B = A[A[:, 0] == 1], B[B[:, 0] == 1]
    A = np.ascontiguousarray(A[:, 1:3])
    B = np.ascontiguousarray(B[:, 1:3])
    base = iid.removesuffix(".dim1")
    if base == "gudhi.bottleneck":
        fn = lambda: gudhi.bottleneck_distance(A, B)
    elif base == "hera.bottleneck":
        fn = lambda: gudhi.hera.bottleneck_distance(A, B, delta=0)
    elif base == "persim.bottleneck":
        import persim
        fn = lambda: persim.bottleneck(A, B)
    elif base == "hera.wasserstein":
        fn = lambda: gudhi.hera.wasserstein_distance(A, B, order=p["q"], internal_p=np.inf, delta=p["delta"])
    elif base == "hera.wasserstein.tight":
        fn = lambda: gudhi.hera.wasserstein_distance(A, B, order=p["q"], internal_p=np.inf, delta=p["delta_tight"])
    elif base == "pot.wasserstein":
        import gudhi.wasserstein
        fn = lambda: gudhi.wasserstein.wasserstein_distance(A, B, order=p["q"], internal_p=np.inf)
    return fn, lambda res, out: {"kind": "scalar", "value": float(res)}


# --- cubical ------------------------------------------------------------------------

@impl("gudhi.cubical.cells", "gudhi.cubical.T", "gudhi.cubical.V", "tcripser.T", "cripser.V")
def _cubical(iid, data, p):
    import gudhi
    img = load(data["grid"])
    nd = img.ndim
    if iid == "gudhi.cubical.cells":
        fn = lambda: gudhi.CubicalComplex(top_dimensional_cells=img).all_cells()

        def summarize(res, out):
            return complex_summary(out, iid, np.zeros(res.size), np.sort(res, axis=None))
        return fn, summarize
    if iid in ("gudhi.cubical.T", "gudhi.cubical.V"):
        kw = "top_dimensional_cells" if iid.endswith("T") else "vertices"

        def fn():
            cc = gudhi.CubicalComplex(**{kw: img})
            cc.compute_persistence(homology_coeff_field=p["coeff"])
            return [cc.persistence_intervals_in_dimension(d) for d in range(nd)]
        return fn, lambda res, out: diagram_summary(out, iid, diagram_rows(res))
    import cripser
    import tcripser
    mod = tcripser if iid == "tcripser.T" else cripser
    fn = lambda: mod.computePH(img, maxdim=nd - 1)

    def summarize(res, out):
        rows = np.array(res[:, :3], dtype=np.float64)
        rows[rows[:, 2] >= 1e300, 2] = np.inf
        return diagram_summary(out, iid, rows)
    return fn, summarize


# --- zigzag -------------------------------------------------------------------------

@impl("dionysus.zigzag")
def _dionysus(iid, data, p):
    import dionysus as d
    ops = load(f"{data['zigzag']}_ops")
    cells = load(f"{data['zigzag']}_cells")
    times = [[] for _ in range(len(cells))]
    for idx, cid in enumerate(ops[:, 1]):
        times[int(cid)].append(idx)
    used = [i for i in range(len(cells)) if times[i]]
    f = d.Filtration([d.Simplex([int(v) for v in cells[i] if v >= 0]) for i in used])
    tl = [times[i] for i in used]
    fn = lambda: d.zigzag_homology_persistence(f, tl, prime=2)

    def summarize(res, out):
        _, dgms, _ = res
        rows = [(dim, pt.birth, pt.death) for dim, dg in enumerate(dgms) for pt in dg]
        return {"kind": "bars", **write_rows(out, iid, "bars", np.array(rows, dtype=np.float64).reshape(-1, 3))}
    return fn, summarize


# --- k-fold cover: rhomboidtiling reference binary (native C++/CGAL) ----------------

@impl("rhomboid.fslices")
def _rhomboid(iid, data, p):
    if not RHOMBOID:
        raise RuntimeError("set RHOMBOID_ORACLE to the rhomboidtiling CLI (scripts/prepare_rhomboid_oracle.py)")
    X = load(data["points"])
    k = p["k"]
    tmp = tempfile.mkdtemp(prefix="rhomboid_")
    inp = os.path.join(tmp, "in.txt")
    with open(inp, "w") as fh:
        for row in X:
            fh.write(" ".join(repr(float(c)) for c in row) + "\n")
    outp = os.path.join(tmp, "out.txt")

    def fn():
        return subprocess.run([RHOMBOID, inp, outp, "3", str(k), "fslices"], check=True, capture_output=True)

    def summarize(res, out):
        import re
        cell_re = re.compile(r"^\(\[(.*)\], ([-0-9.eE+]+)\)\s*$")
        sub_re = re.compile(r"\[([\d,\s]*)\]")
        current, verts, counts = None, {}, {}
        with open(outp) as fh:
            for line in fh:
                if line.startswith("Slice "):
                    current = int(line.split()[1].rstrip(":"))
                    continue
                if current != k:
                    continue
                m = cell_re.match(line)
                if not m:
                    continue
                subs = [tuple(sorted(int(x) for x in g.replace(" ", "").split(",") if x)) for g in sub_re.findall(m.group(1))]
                counts[len(subs) - 1] = counts.get(len(subs) - 1, 0) + 1
                if len(subs) == 1:
                    verts[subs[0]] = float(m.group(2))
        keys = sorted(verts)
        path = pathlib.Path(out) / f"py__{iid}__mosaic.json"
        path.write_text(json.dumps({"vertices": [list(v) for v in keys], "radii": [verts[v] for v in keys]}))
        return {"kind": "kfold", "file": str(path), "cells_by_dim": counts, "provenance": _rhomboid_provenance()}
    return fn, summarize


def _rhomboid_provenance():
    f = pathlib.Path(RHOMBOID).with_name("provenance.json")
    try:
        return json.loads(f.read_text())
    except Exception:
        return {"oracle": RHOMBOID}


# --- volume-optimal cycles (HomCloud) ------------------------------------------------

def _hc_node(n):
    return (n.birth_time(), n.death_time(), n.volume_simplices_symbols(), n.boundary_symbols())


@impl("homcloud.phtrees.all", "homcloud.phtrees.one", "homcloud.lp.one")
def _homcloud(iid, data, p):
    import homcloud.interface as hc
    X = load(data["points"])
    b, d = p["birth"], p["death"]
    if iid == "homcloud.phtrees.all":
        def fn():
            pdl = hc.PDList.from_alpha_filtration(X, save_boundary_map=True, save_phtrees=True)
            nodes = pdl.dth_diagram(2).load_phtrees().all_nodes
            return [_hc_node(n) for n in nodes if n.living()]
    elif iid == "homcloud.phtrees.one":
        def fn():
            pdl = hc.PDList.from_alpha_filtration(X, save_boundary_map=True, save_phtrees=True)
            return [_hc_node(pdl.dth_diagram(2).load_phtrees().pair_node_nearest_to(b, d))]
    else:
        def fn():
            pdl = hc.PDList.from_alpha_filtration(X, save_boundary_map=True)
            pair = pdl.dth_diagram(2).nearest_pair_to(b, d)
            ov = pair.optimal_volume()
            return [(pair.birth, pair.death, ov.volume_simplices_symbols(), ov.boundary_symbols())]

    def summarize(res, out):
        cycles = []
        for birth, death, vol, bnd in res:
            cycles.append({"birth": float(birth), "death": float(death),
                           "volume": sorted(sorted(int(v) for v in s) for s in vol),
                           "boundary": sorted(sorted(int(v) for v in s) for s in bnd)})
        cycles.sort(key=lambda c: (c["birth"], c["death"]))
        path = pathlib.Path(out) / f"py__{iid}__voc.json"
        path.write_text(json.dumps(cycles))
        return {"kind": "voc", "file": str(path), "count": len(cycles)}
    return fn, summarize


# ---------------------------------------------------------------------------
# protocol loop
# ---------------------------------------------------------------------------

STATE = {"fns": {}, "kept": {}}


def handle(req):
    cmd = req["cmd"]
    if cmd == "hello":
        return {"pid": os.getpid(), "versions": versions(), "licences": licences(), "executable": sys.executable,
                "threads_env": {k: os.environ.get(k) for k in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS",
                                                                 "MKL_NUM_THREADS", "VECLIB_MAXIMUM_THREADS",
                                                                 "NUMEXPR_NUM_THREADS")}}
    if cmd == "setup":
        STATE["fns"].clear()
        STATE["kept"].clear()
        gc.collect()
        t0 = time.perf_counter()
        for spec in req["impls"]:
            factory = IMPLS[spec["id"]]
            STATE["fns"][spec["id"]] = factory(spec["id"], spec.get("data", {}), spec.get("params", {}))
        return {"setup_ms": (time.perf_counter() - t0) * 1e3}
    if cmd == "run":
        # `reps` > 1 (the size sweeps): the callable runs reps times back to back and
        # the reply is the time per call; rebinding `res` frees the previous result
        # inside the timer, as the Node worker releases its previous result.
        fn, _ = STATE["fns"][req["impl"]]
        reps = int(req.get("reps", 1))
        STATE["kept"].pop(req["impl"], None)
        gc.collect()
        c0 = time.process_time()
        t0 = time.perf_counter()
        res = fn()
        for _ in range(reps - 1):
            res = fn()
        t1 = time.perf_counter()
        c1 = time.process_time()
        if req.get("keep"):
            STATE["kept"][req["impl"]] = res
        del res
        return {"ms": (t1 - t0) * 1e3 / reps, "cpu_ms": (c1 - c0) * 1e3 / reps, "reps": reps}
    if cmd == "summarize":
        _, summarize = STATE["fns"][req["impl"]]
        res = STATE["kept"].pop(req["impl"])
        return {"summary": summarize(res, req["out"])}
    if cmd == "teardown":
        STATE["fns"].clear()
        STATE["kept"].clear()
        gc.collect()
        return {}
    raise ValueError(f"unknown command {cmd}")


def main():
    for line in sys.stdin:
        line = line.strip()
        if not line:
            continue
        try:
            req = json.loads(line)
            reply = {"ok": True, **handle(req)}
        except Exception as ex:  # report, keep serving
            reply = {"ok": False, "error": f"{type(ex).__name__}: {ex}", "trace": traceback.format_exc()[-2000:]}
        PROTO.write(json.dumps(reply) + "\n")
        PROTO.flush()


if __name__ == "__main__":
    main()
