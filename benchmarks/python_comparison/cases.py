"""The benchmark plan: what is compared with what, on which inputs.

A group is one input at one size. Every implementation in a group (ours and
Python's) gets the same input files and the same parameters, and the
orchestrator interleaves them round by round. `pairs` says which Python call is
the counterpart of which of our functions and how their outputs are compared.

Implementation ids on our side are the keys of adapter.mjs OURS; on the Python
side the keys of py_worker.py IMPLS. An API that renames functions needs only
adapter.mjs and the `ours` ids below updated. The ids are those of the 0.3 API
(`@topolab/tda-wasm`); results recorded on earlier builds name the 0.2 methods.

The plan is build-aware: `plan(public)` keeps the pairs whose function the
measured build exports (`public["functions"]`, read from its declarations by
adapter.mjs).
"""
import json
import math
import pathlib

MAN = json.loads((pathlib.Path(__file__).resolve().parent / "data" / "manifest.json").read_text())
P = MAN["params"]

# ---------------------------------------------------------------------------
# Python counterparts: library, call, parameters (rendered into RESULTS.md)
# ---------------------------------------------------------------------------
PY = {
    "gudhi.rips.filtration": "GUDHI `RipsComplex(points, max_edge_length=t).create_simplex_tree(max_dimension=3)` + `list(get_filtration())`",
    "gudhi.rips.tree": "GUDHI `RipsComplex(points, max_edge_length=t).create_simplex_tree(max_dimension=3)` (tree kept in C++)",
    "gudhi.rips.persistence": "GUDHI `RipsComplex(...).create_simplex_tree(3)` + `compute_persistence(homology_coeff_field=2, persistence_dim_max=True)` + `persistence_intervals_in_dimension(0..3)`",
    "gudhi.rips.filtration+persistence": "GUDHI `RipsComplex(...).create_simplex_tree(3)` + `list(get_filtration())` + `compute_persistence(2, persistence_dim_max=True)` + intervals",
    "gudhi.rips_dm.filtration": "GUDHI `RipsComplex(distance_matrix=D, max_edge_length=t).create_simplex_tree(3)` + `list(get_filtration())`",
    "ripser.points": "ripser.py `ripser(X, maxdim, coeff=2)`, threshold only where the group has one",
    "ripser.points.cocycles": "ripser.py `ripser(X, maxdim=1, coeff=2, do_cocycles=True)` (no threshold; cocycles, not cycles)",
    "ripser.dm": "ripser.py `ripser(D, maxdim=1, coeff=2, distance_matrix=True)` (no threshold)",
    "ripser.dm.cocycles": "ripser.py `ripser(D, maxdim=1, coeff=2, distance_matrix=True, do_cocycles=True)`",
    "gudhi.ripspers.points": "GUDHI `sklearn.RipsPersistence(homology_dimensions=[0..maxdim], homology_coeff_field=2, n_jobs=1).fit_transform([X])`, threshold only where the group has one",
    "gudhi.ripspers.dm": "GUDHI `sklearn.RipsPersistence([0,1], input_type='full distance matrix', homology_coeff_field=2, n_jobs=1)` (no threshold)",
    "rhomboid.fslices": "native reference, not Python: `geoo89/rhomboidtiling` CLI `oracle in.txt out.txt 3 k fslices` (C++/CGAL; wall time of the process, text output included)",
    "gudhi.dcech.filtration": "GUDHI `DelaunayCechComplex(points, precision='fast').create_simplex_tree(max_alpha_square=r^2, output_squared_values=False)` + `list(get_filtration())`",
    "gudhi.dcech.tree": "GUDHI `DelaunayCechComplex(points, precision='fast').create_simplex_tree(r^2, output_squared_values=False)` (tree kept in C++)",
    "gudhi.dcech.persistence": "GUDHI `DelaunayCechComplex(points, precision='fast').create_simplex_tree(r^2, False)` + `compute_persistence(2, True)` + intervals",
    "gudhi.witness.filtration": "GUDHI `subsampling.choose_n_farthest_points(X, L, starting_point=0)` + `EuclideanWitnessComplex(landmarks, X).create_simplex_tree(max_alpha_square=a2, limit_dimension=3)` + `list(get_filtration())`",
    "gudhi.st.persistence": "GUDHI `SimplexTree()` + `insert_batch(vertices_d, filtrations_d)` per dimension + `compute_persistence(2, persistence_dim_max=True)` + intervals",
    "gudhi.st.betti": "GUDHI `SimplexTree()` + `insert_batch` of the simplices with filtration <= f (NumPy mask inside the timer, as our method filters internally) + `compute_persistence(2, True)` + `betti_numbers()`",
    "gudhi.st.betticurve": "GUDHI `SimplexTree()` + `insert_batch` + `compute_persistence(2, True)` + `representations.BettiCurve(predefined_grid=grid)` per dimension",
    "gudhi.landscape": "GUDHI `representations.Landscape(num_landscapes=2, resolution=R, sample_range=[0,1])` (levels 1-2; values x sqrt(2) by convention)",
    "persim.landscape": "persim `PersLandscapeApprox(start=0, stop=1, num_steps=R, dgms=[dgm], hom_deg=0)` (all levels; snaps pairs to the grid)",
    "gudhi.image": "GUDHI `representations.PersistenceImage(bandwidth=s, weight=lambda x: x[1], resolution=[W,H], im_range=pixel centres)` (normalized Gaussian)",
    "persim.image": "persim `PersistenceImager(birth_range, pers_range, pixel_size, weight='persistence', weight_params={'n':1}, kernel_params={'sigma': s^2 I}).transform(dgm)` (Gaussian integrated over pixels)",
    "gudhi.bottleneck": "GUDHI `bottleneck_distance(A, B)` (CGAL-based; default `e`: additive error below the smallest positive double)",
    "hera.bottleneck": "GUDHI `hera.bottleneck_distance(A, B, delta=0)` (exact)",
    "persim.bottleneck": "persim `bottleneck(A, B)` (exact)",
    "gudhi.bottleneck.dim1": "GUDHI `bottleneck_distance(A1, B1)` on the H1 pairs",
    "hera.bottleneck.dim1": "GUDHI `hera.bottleneck_distance(A1, B1, delta=0)` on the H1 pairs",
    "persim.bottleneck.dim1": "persim `bottleneck(A1, B1)` on the H1 pairs",
    "hera.wasserstein": "GUDHI `hera.wasserstein_distance(A, B, order=2, internal_p=inf, delta=0.01)` (Hera's default 1% bound)",
    "hera.wasserstein.tight": "GUDHI `hera.wasserstein_distance(A, B, order=2, internal_p=inf, delta=1e-6)` (Hera at a 1e-6 relative bound)",
    "hera.wasserstein.tight.dim1": "GUDHI `hera.wasserstein_distance(A1, B1, order=2, internal_p=inf, delta=1e-6)` on the H1 pairs",
    "pot.wasserstein": "GUDHI `wasserstein.wasserstein_distance(A, B, order=2, internal_p=inf)` (POT, exact)",
    "hera.wasserstein.dim1": "GUDHI `hera.wasserstein_distance(A1, B1, order=2, internal_p=inf, delta=0.01)` on the H1 pairs",
    "pot.wasserstein.dim1": "GUDHI `wasserstein.wasserstein_distance(A1, B1, order=2, internal_p=inf)` (POT, exact) on the H1 pairs",
    "gudhi.cubical.cells": "GUDHI `CubicalComplex(top_dimensional_cells=img).all_cells()` (all cell values, grid order)",
    "gudhi.cubical.T": "GUDHI `CubicalComplex(top_dimensional_cells=img)` + `compute_persistence(homology_coeff_field=2)` + intervals",
    "gudhi.cubical.V": "GUDHI `CubicalComplex(vertices=img)` + `compute_persistence(homology_coeff_field=2)` + intervals",
    "tcripser.T": "CubicalRipser `tcripser.computePH(img, maxdim=d-1)` (T-construction)",
    "cripser.V": "CubicalRipser `cripser.computePH(img, maxdim=1)` (V-construction)",
    "dionysus.zigzag": "Dionysus 2 `zigzag_homology_persistence(Filtration(cells), times, prime=2)` (times = operation index)",
    "homcloud.phtrees.all": "HomCloud `PDList.from_alpha_filtration(X, save_boundary_map=True, save_phtrees=True)` + `dth_diagram(2).load_phtrees().all_nodes` + per living node `volume_simplices_symbols()`, `boundary_symbols()`",
    "homcloud.phtrees.one": "HomCloud `from_alpha_filtration(X, save_boundary_map=True, save_phtrees=True)` + `load_phtrees().pair_node_nearest_to(b, d)` + its volume and boundary",
    "homcloud.lp.one": "HomCloud `from_alpha_filtration(X, save_boundary_map=True)` + `dth_diagram(2).nearest_pair_to(b, d).optimal_volume()` (LP, CBC) + its volume and boundary",
}
for prec in ("fast", "safe"):
    PY[f"gudhi.alpha.{prec}.filtration"] = f"GUDHI `AlphaComplex(points, precision='{prec}').create_simplex_tree()` + `list(get_filtration())`"
    PY[f"gudhi.alpha.{prec}.tree"] = f"GUDHI `AlphaComplex(points, precision='{prec}').create_simplex_tree()` (tree kept in C++)"
    PY[f"gudhi.alpha.{prec}.persistence"] = f"GUDHI `AlphaComplex(points, precision='{prec}').create_simplex_tree()` + `compute_persistence(2, persistence_dim_max=True)` + intervals"
    PY[f"gudhi.alpha.{prec}.filtration+persistence"] = f"GUDHI `AlphaComplex(points, precision='{prec}').create_simplex_tree()` + `list(get_filtration())` + `compute_persistence(2, True)` + intervals"


def pair(ours, py, cmp, tol="f64", **kw):
    """kw: note, dims, ref, map, py_scale, same_complex=False (different complexes by design),
    like=False (timed for reference, not counted as like-for-like)."""
    return {"ours": ours, "py": py, "cmp": cmp, "tol": tol, **kw}


def G(gid, family, size, label, data, params, pairs, ours_only=(), py_data=None):
    ours = []
    pys = []
    for p in pairs:
        if p["ours"] not in ours:
            ours.append(p["ours"])
        if p["py"] not in pys:
            pys.append(p["py"])
    for o in ours_only:
        ours.append(o)
    return {"id": gid, "family": family, "size": size, "label": label, "data": data, "py_data": py_data or data,
            "params": params, "ours": ours, "py": pys, "pairs": pairs, "ours_only": list(ours_only)}


GROUPS_ALL = []
GROUPS = GROUPS_ALL  # the full, unfiltered plan; use plan(public) for a given build
DIFF_COMPLEX = "Cech is a different (larger) complex than GUDHI's Delaunay-Cech complex, with the same diagram"
CECH_PERSISTENCE = ("for points in dimension 1 to 3 `cechPersistence` computes on the Delaunay-Cech complex, "
                    "the complex GUDHI builds here")
TWO_CALLS_RIPS = ("two calls: `persistence(ripsComplex(points, ...))`; `ripsPersistence` computes the diagram "
                  "without building the complex")
REPS_CYCLES = ("ours: cycles (homology, the default kind); ripser.py: cocycles (cohomology). Pairs compared; "
               "representatives counted")
REPS_COCYCLES = "both sides cocycles (ours `{ kind: 'cocycles' }`): the like-for-like representative row. Pairs compared"
MERGED = "every pair of both dimensions as one diagram, as the Python call takes them"


# ---------------------------------------------------------------------------
# families: one function per input family returns the group for one input at
# one size. The S/L plan (GROUPS) and the size sweeps (SWEEP_GROUPS, sweep.py)
# both call them, so a sweep point at the S or L size is the S or L group.
# ---------------------------------------------------------------------------
def rips_tree_group(gid, size, n, thr, points):
    prm = {"dim": 3, "thr": thr, "maxSimplexDim": 3, "coeff": 2}
    return G(gid, "Rips and Ripser", size, f"{n}-point noisy torus in R^3, edge length <= {thr}, simplices up to dim 3",
             {"points": points}, prm, [
                 pair("ripsComplex", "gudhi.rips.filtration", "complex"),
                 pair("ripsComplex:persistence", "gudhi.rips.filtration+persistence", "complex+diagram",
                      note=TWO_CALLS_RIPS),
             ])


def rips_tree_dm_group(gid, size, n, thr, dm):
    prm = {"dim": 3, "thr": thr, "maxSimplexDim": 3, "coeff": 2}
    return G(gid, "Rips and Ripser", size, f"{n}x{n} distance matrix of the same torus, edge length <= {thr}, dim <= 3",
             {"dm": dm}, {**prm, "n": n}, [
                 pair("ripsComplex:distances", "gudhi.rips_dm.filtration", "complex"),
             ])


def ripser_group(gid, size, n, points):
    prm = {"dim": 3, "maxDim": 1, "coeff": 2, "n": n}
    return G(gid, "Rips and Ripser", size, f"{n}-point noisy torus in R^3, complete Rips (no threshold), H0-H1",
             {"points": points}, prm, [
                 pair("ripsPersistence", "ripser.points", "diagram", "f32"),
                 pair("ripsPersistence", "gudhi.ripspers.points", "diagram", "f64"),
                 pair("ripsPersistence:cycles", "ripser.points.cocycles", "diagram", "f32", note=REPS_CYCLES),
                 pair("ripsPersistence:cocycles", "ripser.points.cocycles", "diagram", "f32", note=REPS_COCYCLES),
             ])


def ripser_dm_group(gid, size, n, dm):
    prm = {"dim": 3, "maxDim": 1, "coeff": 2, "n": n}
    return G(gid, "Rips and Ripser", size, f"{n}x{n} distance matrix of the same torus, complete Rips, H0-H1",
             {"dm": dm}, prm, [
                 pair("ripsPersistence:distances", "ripser.dm", "diagram", "f32"),
                 pair("ripsPersistence:distances", "gudhi.ripspers.dm", "diagram", "f64"),
                 pair("ripsPersistence:distances,cycles", "ripser.dm.cocycles", "diagram", "f32", note=REPS_CYCLES),
                 pair("ripsPersistence:distances,cocycles", "ripser.dm.cocycles", "diagram", "f32", note=REPS_COCYCLES),
             ])


def rips_thr_group(gid, size, n, thr, points):
    """Rips persistence with a threshold, H0-H2: ripsPersistence(points, { maxDim: 2, maxEdgeLength })."""
    prm = {"dim": 3, "maxDim": 2, "thr": thr, "maxSimplexDim": 3, "coeff": 2}
    tree = "GUDHI's simplex tree also reports H3 (never-dying classes of the truncated complex); H0-H2 compared"
    return G(gid, "Rips and Ripser", size, f"{n}-point noisy torus in R^3, edge length <= {thr}, H0-H2",
             {"points": points}, prm, [
                 pair("ripsPersistence", "gudhi.ripspers.points", "diagram", "f64"),
                 pair("ripsPersistence", "ripser.points", "diagram", "f32"),
                 pair("ripsPersistence", "gudhi.rips.persistence", "diagram", "f64", dims=[0, 1, 2], note=tree),
             ])


def alpha_group(gid, size, n, points):
    prs = []
    for prec in ("fast", "safe"):
        prs += [
            pair("alphaComplex", f"gudhi.alpha.{prec}.filtration", "complex"),
            pair("alphaPersistence", f"gudhi.alpha.{prec}.persistence", "diagram"),
            pair("alphaPersistence:complex", f"gudhi.alpha.{prec}.filtration+persistence", "complex+diagram",
                 note="`alphaPersistence(points, { complex: true })`: the diagram and the complex"),
        ]
    return G(gid, "Alpha complexes", size, f"{n} uniform points in [0,1]^3 (unweighted)",
             {"points": points}, {"coeff": 2}, prs)


def cech_group(gid, size, n, r, points):
    return G(gid, "Simplicial complexes", size, f"{n}-point noisy torus in R^3, radius <= {r}, simplices up to dim 3",
             {"points": points}, {"dim": 3, "maxRadius": r, "maxSimplexDim": 3, "coeff": 2}, [
                 pair("cechComplex", "gudhi.dcech.filtration", "complex", note=DIFF_COMPLEX, same_complex=False),
                 pair("cechPersistence", "gudhi.dcech.persistence", "diagram", note=CECH_PERSISTENCE),
                 # GUDHI's DelaunayCechComplex is the same complex
                 pair("delaunayCechComplex", "gudhi.dcech.filtration", "complex"),
             ])


def witness_group(gid, size, n, L, a2, points):
    return G(gid, "Simplicial complexes", size,
             f"{n} uniform points in [0,1]^3 as witnesses, {L} farthest-point landmarks, alpha^2 <= {a2}",
             {"points": points}, {"dim": 3, "landmarks": L, "maxAlphaSquare": a2, "maxSimplexDim": 3}, [
                 pair("witnessComplex", "gudhi.witness.filtration", "complex"),
                 pair("witnessComplex:objects", "gudhi.witness.filtration", "complex", like=False,
                      note="the same call with materialize() of its typed arrays inside the timer: "
                           "timed for reference, not counted"),
             ])


def persistence_group(gid, size, n, cname, grid):
    """Persistence of a given complex, Betti numbers, Betti curve."""
    c = P[cname]
    from_complex = "ours times `persistence` of the complex and the reading of its diagram, as GUDHI's row starts from the complex"
    return G(gid, "Persistent homology and persistence representations", size,
             f"Rips complex of the {n}-point torus ({c['num_simplices']:,} simplices, dim <= 3), given as input",
             {"complex": cname, "grid": grid}, {"coeff": 2, "value": c["betti_value"]}, [
                 pair("persistence", "gudhi.st.persistence", "diagram"),
                 pair("bettiNumbers", "gudhi.st.betti", "ints", "exact", note=from_complex),
                 pair("bettiCurve", "gudhi.st.betticurve", "array", "exact", note=from_complex),
             ])


def landscape_group(gid, size, n, diagram, grid, lp):
    return G(gid, "Persistent homology and persistence representations", size,
             f"{n}-pair diagram, level {lp['level']} at {lp['points']} points of [0,1]",
             {"diagram": diagram, "grid": grid}, {"level": lp["level"]}, [
                 pair("persistenceLandscape", "gudhi.landscape", "array", "f64", py_scale=1 / math.sqrt(2),
                      note="GUDHI's values are sqrt(2) x the tent function; divided out"),
                 pair("persistenceLandscape", "persim.landscape", "array", "grid",
                      note="persim snaps each pair to the nearest grid point, which moves a tent by at most half a grid step: that is the tolerance"),
             ])


def image_group(gid, size, n, diagram, ip):
    s = ip["sigma"]
    W, H = ip["resolution"]
    dx = (ip["bounds"][1] - ip["bounds"][0]) / W
    return G(gid, "Persistent homology and persistence representations", size,
             f"{n}-pair diagram, {W}x{H} image of [0,1]^2 (birth, persistence), sigma {s}, weight = persistence",
             {"diagram": diagram}, ip, [
                 pair("persistenceImage", "gudhi.image", "array", "f64", py_scale=2 * math.pi * s * s,
                      note="GUDHI normalizes the Gaussian by 1/(2 pi sigma^2); multiplied back"),
                 pair("persistenceImage", "persim.image", "array", "approx", py_scale=2 * math.pi * s * s / (dx * dx),
                      note="persim integrates the Gaussian over each pixel; ours samples it at the pixel centre"),
             ])


def wasserstein_pairs():
    """Ours is exact, so POT's exact solver and Hera at 1e-6 are the like-for-like counterparts; Hera at 1%
    is kept for reference (a coarser precision class), not counted."""
    hera1 = "Hera at its default 1% bound, a coarser precision class than the exact solver; timed for reference, not counted"
    out = []
    for f, sfx, extra in (("diagramWasserstein:merged", "", {"note": MERGED}), ("diagramWasserstein", ".dim1", {})):
        out += [
            pair(f, f"pot.wasserstein{sfx}", "scalar", "f64", **extra),
            pair(f, f"hera.wasserstein.tight{sfx}", "scalar", "tight", **extra),
            pair(f, f"hera.wasserstein{sfx}", "scalar", "within1pc", like=False, note=hera1),
        ]
    return out


# persim's bottleneck is roughly cubic: measured 9.1 s at 500 pairs, 31 s at 1,000 and 100 s at
# 2,000 on this machine, so it is run up to 500 pairs (S/L: on the 200-pair inputs only).
PERSIM_BOTTLENECK_MAX = 500


def bottleneck_group(gid, size, n, a, b, persim):
    return G(gid, "Distances between diagrams", size, f"two {n}-pair diagrams (half H0, half H1), all pairs / H1 only",
             {"a": a, "b": b}, {"dimension": 1}, [
                 pair("diagramBottleneck:merged", "gudhi.bottleneck", "scalar", note=MERGED),
                 pair("diagramBottleneck:merged", "hera.bottleneck", "scalar", note=MERGED),
                 pair("diagramBottleneck", "gudhi.bottleneck.dim1", "scalar"),
                 pair("diagramBottleneck", "hera.bottleneck.dim1", "scalar"),
             ] + ([
                 pair("diagramBottleneck:merged", "persim.bottleneck", "scalar", note=MERGED),
                 pair("diagramBottleneck", "persim.bottleneck.dim1", "scalar"),
             ] if persim else []))


def wasserstein_group(gid, size, n, a, b):
    return G(gid, "Distances between diagrams", size, f"two {n:,}-pair diagrams, q = 2, L-infinity ground metric, all pairs / H1 only"
             if n == 4000 else f"two {n}-pair diagrams, q = 2, L-infinity ground metric, all pairs / H1 only",
             {"a": a, "b": b}, {"dimension": 1, "q": 2, "delta": 0.01, "delta_tight": 1e-6}, wasserstein_pairs())


CRIPSER = "CubicalRipser starts a second thread internally (std::thread in its binary), out of reach of the thread variables; see the thread check under Run"
CELLS_NOTE = "ours also returns the cells in filtration order; GUDHI returns grid order"


def cubical_cells_2d_group(gid, size, s2, grid):
    return G(gid, "Cubical complexes", size, f"{s2}x{s2} smooth image, all cells", {"grid": grid}, {"shape": [s2, s2]}, [
        pair("cubicalComplex", "gudhi.cubical.cells", "complex", "exact", note=CELLS_NOTE),
    ])


def cubical_cells_3d_group(gid, size, s3, grid):
    return G(gid, "Cubical complexes", size, f"{s3}^3 smooth volume, all cells", {"grid": grid}, {"shape": [s3, s3, s3]}, [
        pair("cubicalComplex", "gudhi.cubical.cells", "complex", "exact", note=CELLS_NOTE),
    ])


def cubical_T2d_group(gid, size, s2, grid):
    return G(gid, "Cubical complexes", size, f"{s2}x{s2} smooth image, T-construction (values on pixels)",
             {"grid": grid}, {"shape": [s2, s2], "coeff": 2}, [
                 pair("cubicalPersistence", "gudhi.cubical.T", "diagram", "exact"),
                 pair("cubicalPersistence", "tcripser.T", "diagram", "exact", note=CRIPSER),
             ])


def cubical_V2d_group(gid, size, s2, grid):
    return G(gid, "Cubical complexes", size, f"{s2}x{s2} smooth image, V-construction (values on vertices)",
             {"grid": grid}, {"shape": [s2, s2], "coeff": 2}, [
                 pair("cubicalPersistence:V", "gudhi.cubical.V", "diagram", "exact"),
                 pair("cubicalPersistence:V", "cripser.V", "diagram", "exact", note=CRIPSER),
             ])


def cubical_T3d_group(gid, size, s3, grid):
    return G(gid, "Cubical complexes", size, f"{s3}^3 smooth volume, T-construction",
             {"grid": grid}, {"shape": [s3, s3, s3], "coeff": 2}, [
                 pair("cubicalPersistence", "gudhi.cubical.T", "diagram", "exact"),
                 pair("cubicalPersistence", "tcripser.T", "diagram", "exact", note=CRIPSER),
             ])


def zigzag_group(gid, size, zname, z):
    return G(gid, "Zigzag persistence", size,
             f"sliding-window Rips zigzag: {z['points']}-point noisy circle, r = {z['rips_radius']}, window {z['window']}, "
             f"{z['num_ops']:,} operations ({z['max_live_cells']:,} live cells at most)",
             {"zigzag": zname}, {}, [
                 pair("zigzagPersistence:index", "dionysus.zigzag", "bars", "exact", map="index",
                      note="operations without values: the bars on operation indices"),
                 pair("zigzagPersistence", "dionysus.zigzag", "bars", "exact", map="filtration",
                      note="every operation with its value: the bars on values"),
             ])


def kfold_group(gid, size, n, points):
    note = "rhomboidtiling is the C++/CGAL reference (no Python counterpart exists); it builds orders 1..k and writes them as text"
    return G(gid, "k-fold cover (multicover)", size, f"{n} uniform points in [-1,1]^3, k = 3",
             {"points": points}, {"k": 3, "coeff": 2}, [
                 pair("kFoldCoverComplex", "rhomboid.fslices", "kfold", "f64", note=note),
                 pair("kFoldCoverPersistence:complex", "rhomboid.fslices", "kfold", "f64",
                      note=note + "; ours also computes persistence (`complex: true` returns the mosaic)"),
             ])


def voc_group(gid, size, n, points, v):
    note = "points in, cycles out on both sides: ours times `alphaComplex` + `volumeOptimalCycles`"
    pairs_ = [
        pair("volumeOptimalCycles", "homcloud.phtrees.all", "voc", note=note),
        pair("volumeOptimalCycles:pair", "homcloud.phtrees.one", "voc", note=note),
        pair("volumeOptimalCycles:pair", "homcloud.lp.one", "voc", note=note + "; HomCloud solves an LP here"),
    ]
    return G(gid, "Volume-optimal cycles", size,
             f"{n} uniform points in [0,1]^3, alpha filtration, H2 ({v['num_h2_pairs']:,} pairs); single pair = the most persistent",
             {"points": points}, {"birth": v["birth"], "death": v["death"]}, pairs_,
             ours_only=["volumeOptimalCycles:complexIn", "volumeOptimalCycles:pair,complexIn"])


# ---------------------------------------------------------------------------
# the S/L plan (RESULTS.md): two sizes per family, in the order of every run so far
# ---------------------------------------------------------------------------
for size, n, thr in (("S", 200, 0.7), ("L", 2000, 0.3)):
    GROUPS.append(rips_tree_group(f"rips_tree.{size}", size, n, thr, f"torus3d_{n}"))
    GROUPS.append(rips_tree_dm_group(f"rips_tree_dm.{size}", size, n, thr, f"dm_torus3d_{n}"))

# --- complete Rips persistence (Ripser path, Rust core): no threshold anywhere -----
for size, n in (("S", 200), ("L", 1000)):
    GROUPS.append(ripser_group(f"ripser.{size}", size, n, f"torus3d_{n}"))
    GROUPS.append(ripser_dm_group(f"ripser_dm.{size}", size, n, f"dm_torus3d_{n}"))

for size, n, thr in (("S", 200, 0.7), ("L", 2000, 0.3)):
    GROUPS.append(rips_thr_group(f"rips_thr.{size}", size, n, thr, f"torus3d_{n}"))

for size, n in (("S", 300), ("L", 100000)):
    GROUPS.append(alpha_group(f"alpha.{size}", size, n, f"cube3d_{n}"))

for size, n, r in (("S", 200, 0.35), ("L", 2000, 0.15)):
    GROUPS.append(cech_group(f"cech.{size}", size, n, r, f"torus3d_{n}"))

for size, n, L, a2 in (("S", 300, 30, 0.05), ("L", 10000, 300, 0.005)):
    GROUPS.append(witness_group(f"witness.{size}", size, n, L, a2, f"cube3d_{n}"))

for size, n in (("S", 200), ("L", 2000)):
    GROUPS.append(persistence_group(f"persistence.{size}", size, n, f"ripscplx_{n}", f"bettigrid_{n}"))

for size, n in (("S", 200), ("L", 10000)):
    GROUPS.append(landscape_group(f"landscape.{size}", size, n, f"dgm_rep_{size}", f"landgrid_{size}", P[f"landscape_{size}"]))
    GROUPS.append(image_group(f"image.{size}", size, n, f"dgm_rep_{size}", P[f"image_{size}"]))

for size, n in (("S", 200), ("L", 5000)):
    GROUPS.append(bottleneck_group(f"bottleneck.{size}", size, n, f"dgm_dist_{size}_a", f"dgm_dist_{size}_b", persim=size == "S"))
    GROUPS.append(wasserstein_group(f"wasserstein.{size}", size, n, f"dgm_dist_{size}_a", f"dgm_dist_{size}_b"))

# The exact solver of the engine-routing build refused more than 2^24 arcs (4,095 points a side), so
# the 5,000-pair rows above failed there by design; this is the largest round size it took.
GROUPS.append(wasserstein_group("wasserstein.L4000", "L4000", 4000, "dgm_dist_L4000_a", "dgm_dist_L4000_b"))

for size, s2, s3 in (("S", 64, 16), ("L", 512, 64)):
    GROUPS.append(cubical_cells_2d_group(f"cubical_cells_2d.{size}", size, s2, f"img2d_{s2}"))
    GROUPS.append(cubical_cells_3d_group(f"cubical_cells_3d.{size}", size, s3, f"vol3d_{s3}"))
for size, s2, s3 in (("S", 64, 16), ("L", 1024, 128)):
    GROUPS.append(cubical_T2d_group(f"cubical_T2d.{size}", size, s2, f"img2d_{s2}"))
    GROUPS.append(cubical_V2d_group(f"cubical_V2d.{size}", size, s2, f"img2d_{s2}"))
    GROUPS.append(cubical_T3d_group(f"cubical_T3d.{size}", size, s3, f"vol3d_{s3}"))

for size in ("S", "L"):
    GROUPS.append(zigzag_group(f"zigzag.{size}", size, f"zz_{size}", P[f"zigzag_{size}"]))

for size, n in (("S", 100), ("L", 1000)):
    GROUPS.append(kfold_group(f"kfold.{size}", size, n, f"kfold3d_{n}"))

for size, n in (("S", 200), ("L", 5000)):
    GROUPS.append(voc_group(f"voc.{size}", size, n, f"cube3d_{n}", P[f"voc_{n}"]))


# ---------------------------------------------------------------------------
# the size sweeps (SWEEP.md): every family on the sizes gen_inputs.py drew
# (manifest params "sweep"), roughly log-spaced from tiny to L or beyond. Group
# ids are "<family>.n<size>"; `x` is the size the tables are indexed by.
# ---------------------------------------------------------------------------
SWEEP_GROUPS = []
SW = P.get("sweep", {})


def _sweep(family, x, unit, g):
    g["id"] = f"{family}.n{x}"
    g["x"], g["unit"] = x, unit
    SWEEP_GROUPS.append(g)


def _size(n):
    return f"n={n}"


for r in SW.get("rips", []):
    _sweep("rips_tree", r["n"], "points", rips_tree_group("", _size(r["n"]), r["n"], r["thr"], r["points"]))
    _sweep("rips_tree_dm", r["n"], "points", rips_tree_dm_group("", _size(r["n"]), r["n"], r["thr"], r["dm"]))
for r in SW.get("ripser", []):
    _sweep("ripser", r["n"], "points", ripser_group("", _size(r["n"]), r["n"], r["points"]))
    _sweep("ripser_dm", r["n"], "points", ripser_dm_group("", _size(r["n"]), r["n"], r["dm"]))
for r in SW.get("rips", []):
    _sweep("rips_thr", r["n"], "points", rips_thr_group("", _size(r["n"]), r["n"], r["thr"], r["points"]))
for r in SW.get("alpha", []):
    _sweep("alpha", r["n"], "points", alpha_group("", _size(r["n"]), r["n"], r["points"]))
for r in SW.get("cech", []):
    _sweep("cech", r["n"], "points", cech_group("", _size(r["n"]), r["n"], r["r"], r["points"]))
for r in SW.get("witness", []):
    _sweep("witness", r["n"], "points", witness_group("", _size(r["n"]), r["n"], r["landmarks"], r["maxAlphaSquare"], r["points"]))
for r in SW.get("persistence", []):
    _sweep("persistence", r["n"], "points", persistence_group("", _size(r["n"]), r["n"], r["complex"], r["grid"]))
for r in SW.get("representations", []):
    _sweep("landscape", r["n"], "pairs", landscape_group("", _size(r["n"]), r["n"], r["diagram"], r["grid"], r["landscape"]))
    _sweep("image", r["n"], "pairs", image_group("", _size(r["n"]), r["n"], r["diagram"], r["image"]))
for r in SW.get("distances", []):
    if r["n"] != 4000:
        _sweep("bottleneck", r["n"], "pairs", bottleneck_group("", _size(r["n"]), r["n"], r["a"], r["b"],
                                                               persim=r["n"] <= PERSIM_BOTTLENECK_MAX))
    if r["n"] != 5000:  # above 4,095 points a side the engine-routing build's exact solver refused (S/L row L)
        _sweep("wasserstein", r["n"], "pairs", wasserstein_group("", _size(r["n"]), r["n"], r["a"], r["b"]))
for r in SW.get("cubical_cells_2d", []):
    _sweep("cubical_cells_2d", r["n"], "side", cubical_cells_2d_group("", _size(r["n"]), r["n"], r["grid"]))
for r in SW.get("cubical_cells_3d", []):
    _sweep("cubical_cells_3d", r["n"], "side", cubical_cells_3d_group("", _size(r["n"]), r["n"], r["grid"]))
for r in SW.get("cubical_2d", []):
    _sweep("cubical_T2d", r["n"], "side", cubical_T2d_group("", _size(r["n"]), r["n"], r["grid"]))
    _sweep("cubical_V2d", r["n"], "side", cubical_V2d_group("", _size(r["n"]), r["n"], r["grid"]))
for r in SW.get("cubical_3d", []):
    _sweep("cubical_T3d", r["n"], "side", cubical_T3d_group("", _size(r["n"]), r["n"], r["grid"]))
for r in SW.get("zigzag", []):
    _sweep("zigzag", r["n"], "points", zigzag_group("", _size(r["n"]), r["zigzag"], P[r["params"]]))
for r in SW.get("kfold", []):
    _sweep("kfold", r["n"], "points", kfold_group("", _size(r["n"]), r["n"], r["points"]))
for r in SW.get("voc", []):
    _sweep("voc", r["n"], "points", voc_group("", _size(r["n"]), r["n"], r["points"], P[r["params"]]))

# ---------------------------------------------------------------------------
# public functions with no Python counterpart (functions sharing a reason are
# listed together in RESULTS.md)
# ---------------------------------------------------------------------------
ELLIPSOID_RIPS = ("no fair Python counterpart. The paper's reference implementation (a-zeg/ellipsoids, Python) "
                  "carries no licence and finds each birth radius by bisection to a 1e-3 tolerance, a different "
                  "precision class from ours (double precision, certified); t-uda/ellphi (MIT) solves the pairwise "
                  "birth only, not the complex. Both are used as fixture oracles, run out of tree (WASM_HONESTY.md)")
ELLIPSOID_CECH = ("no Python counterpart to run: the paper's own implementation (shill1729/ellph) carries no licence "
                  "and depends on ALGLIB (GPL/commercial); it has never been run here (WASM_HONESTY.md)")
WING = ("written from Weng-Zhao 2026; the authors' code is in an unreleased fork of a-zeg/ellipsoids "
        "(as of 2026-08-31), so there is no implementation to compare with")
BOX = ("written from the paper: the repository the paper names returned 404 when checked on 2026-09-01 "
       "(WASM_HONESTY.md), so there is nothing to compare with")
NO_COUNTERPART = {
    **{f: ELLIPSOID_RIPS for f in ("ellipsoidRipsComplex", "ellipsoidRipsPersistence")},
    "ellipsoids": ("returns the ellipsoids the ellipsoid complexes fit, for rendering; no Python library "
                   "exposes this step (the reference code above fits the same matrices internally)"),
    **{f: ELLIPSOID_CECH for f in ("ellipsoidCechComplex", "ellipsoidCechPersistence")},
    **{f: WING for f in ("wingComplex", "wingPersistence", "wings")},
    **{f: BOX for f in ("boxFiltration", "boxFiltrationPersistence")},
    "coupledAlphaComplex": "no Python library in this harness builds the coupled alpha complex",
    "load": "module lifecycle: compiles and instantiates the wasm module (time reported under Run)",
    "unload": "module lifecycle teardown; nothing to compute",
    "isLoaded": "module lifecycle flag; nothing to compute",
    "version": "version string; nothing to compute",
    "pointCloud": "converts rows to a point cloud; nothing to compute",
    "materialize": "builds objects from typed arrays (timed inside the `witnessComplex` (objects) row); no computation to compare",
    "flatten": "builds a complex from objects; no computation to compare",
    "insertOp": "builds one zigzag operation; nothing to compute",
    "removeOp": "builds one zigzag operation; nothing to compute",
}


# ---------------------------------------------------------------------------
# the plan for one build
# ---------------------------------------------------------------------------
def plan(public, groups=None):
    """The groups and pairs that apply to the build whose public functions are `public`
    (the `public` reply of js_worker.mjs, also stored in every results JSON). `groups`:
    the S/L plan (GROUPS_ALL, the default) or the size sweeps (SWEEP_GROUPS)."""
    have = set(public.get("functions", []))
    out = []
    for g in (GROUPS_ALL if groups is None else groups):
        pairs = [p for p in g["pairs"] if p["ours"].split(":")[0] in have]
        ours_only = [o for o in g["ours_only"] if o.split(":")[0] in have]
        if not pairs:
            continue
        h = G(g["id"], g["family"], g["size"], g["label"], g["data"], g["params"], pairs, ours_only, g["py_data"])
        h["short"] = g["short"]
        for k in ("x", "unit"):
            if k in g:
                h[k] = g[k]
        out.append(h)
    return out


# ---------------------------------------------------------------------------
# short size labels for the table
# ---------------------------------------------------------------------------
def _shape(name):
    return MAN["datasets"][name]["shape"]


def _short(g):
    fam = g["id"].split(".")[0]
    d, p = g["data"], g["params"]
    if fam in ("rips_tree", "ripser", "rips_thr", "alpha", "cech", "witness", "kfold", "voc"):
        n = _shape(d["points"])[0]
        extra = {"rips_tree": f", r <= {p.get('thr')}", "ripser": ", complete, H0-H1", "rips_thr": f", r <= {p.get('thr')}, H0-H2",
                 "cech": f", r <= {p.get('maxRadius')}",
                 "witness": f", {p.get('landmarks')} landmarks", "kfold": f", k = {p.get('k')}"}.get(fam, "")
        return f"{n:,} pts{extra}"
    if fam in ("rips_tree_dm", "ripser_dm"):
        n = _shape(d["dm"])[0]
        return f"{n:,}^2 matrix" + (f", r <= {p['thr']}" if fam == "rips_tree_dm" else ", complete, H0-H1")
    if fam == "persistence":
        return f"{P[d['complex']]['num_simplices']:,} simplices"
    if fam == "landscape":
        return f"{_shape(d['diagram'])[0]:,} pairs, {_shape(d['grid'])[0]:,} pts"
    if fam == "image":
        return f"{_shape(d['diagram'])[0]:,} pairs, {p['resolution'][0]}^2 px"
    if fam in ("bottleneck", "wasserstein"):
        return f"2 x {_shape(d['a'])[0]:,} pairs"
    if fam.startswith("cubical"):
        s = _shape(d["grid"])
        return "x".join(str(x) for x in s)
    if fam == "zigzag":
        return f"{P['zigzag_' + d['zigzag'][3:]]['num_ops']:,} ops"
    return g["label"]


for _g in GROUPS + SWEEP_GROUPS:
    _g["short"] = _short(_g)
