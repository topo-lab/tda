"""The benchmark plan: what is compared with what, on which inputs.

A group is one input at one size. Every implementation in a group (ours and
Python's) gets the same input files and the same parameters, and the
orchestrator interleaves them round by round. `pairs` says which Python call is
the counterpart of which of our functions and how their outputs are compared.

Implementation ids on our side are the keys of adapter.mjs OURS; on the Python
side the keys of py_worker.py IMPLS. A build that renames methods needs only
adapter.mjs and the `ours` ids below updated.

The plan is build-aware: `plan(public)` keeps the pairs whose function the
measured build exports, and a pair tagged api="old" or api="routed" only for
the feat/fast-alpha API or the engine-routing API (detected by
`computeRipsPersistence`; the integrated typed-array API counts as routed). A
pair tagged with a feature (api="voc-flat", api="voc-typed-out", read from the
build's declarations by adapter.mjs) applies to the builds that have it.
Untagged pairs apply to all.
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
    like=False (timed for reference, not counted as like-for-like), api="old"|"routed"."""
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
DIFF_COMPLEX = "Delaunay-Cech is a different (Delaunay-restricted) complex with the same diagram; diagrams compared in the Pipeline row"
CECH_HANDLE = ("since feat/delaunay-cech the Cech handle holds the Delaunay-Cech complex (points in dimension 1 to 3): "
               "the same complex as GUDHI's, so like-for-like (before: the full Cech complex, a different complex)")
CECH_PIPELINE = ("H0-H2 compared. Before feat/delaunay-cech the dimension-3 truncation of the full Cech complex had spurious "
                 "H3; since then the Pipeline computes on the Delaunay-Cech complex (points in dimension 1 to 3), which has none")

REPLACES_RCP = "routed API: `computeRipsPipeline(..., {withSimplices: true})` replaces the removed `computeRipsComplexPersistence`"
REPLACES_ACP = "routed API: `computeWeightedAlphaPipeline(pts, undefined, 2, {withSimplices: true})` replaces the removed `computeAlphaComplexPersistence`"
TYPED = "routed API: the same method given a Float64Array (it takes a plain array or a Float64Array; the plain-array row is the other one)"

TYPED_FLAT = "flat-API branch: the same method given a Float64Array (plain-array row is the other one)"
TYPED_INTEGRATED = ("integrated API: the same method given a Float64Array; it returns the typed arrays its removed "
                    "`*Flat` twin returned (plain-array row is the other one)")
REPS_CYCLES = ("ours: cycles (homology, the default kind), Rust core (feat/rust-representatives); ripser.py: cocycles "
               "(cohomology). Pairs compared; representatives counted")
REPS_COCYCLES = "both sides cocycles (ours `{ kind: 'cocycles' }`): the like-for-like representative row. Pairs compared"

# ---------------------------------------------------------------------------
# families: one function per input family returns the group for one input at
# one size. The S/L plan (GROUPS) and the size sweeps (SWEEP_GROUPS, sweep.py)
# both call them, so a sweep point at the S or L size is the S or L group.
# ---------------------------------------------------------------------------
def rips_tree_group(gid, size, n, thr, points):
    prm = {"dim": 3, "thr": thr, "maxSimplexDim": 3, "coeff": 2}
    return G(gid, "Rips and Ripser", size, f"{n}-point noisy torus in R^3, edge length <= {thr}, simplices up to dim 3",
             {"points": points}, prm, [
                 pair("computeRipsComplex", "gudhi.rips.filtration", "complex"),
                 pair("computeRipsComplex:typed", "gudhi.rips.filtration", "complex", note=TYPED_FLAT),
                 pair("computeRipsComplexManual", "gudhi.rips.filtration", "complex", api="old"),
                 pair("computeRipsComplexFlat", "gudhi.rips.filtration", "complex"),
                 pair("buildRipsComplexHandle", "gudhi.rips.tree", "complex"),
                 pair("computeRipsPipeline", "gudhi.rips.persistence", "diagram"),
                 pair("computeRipsComplexPersistence", "gudhi.rips.filtration+persistence", "complex+diagram", api="old"),
                 pair("computeRipsPipeline:withSimplices", "gudhi.rips.filtration+persistence", "complex+diagram",
                      api="routed", note=REPLACES_RCP),
             ])


def rips_tree_dm_group(gid, size, n, thr, dm):
    prm = {"dim": 3, "thr": thr, "maxSimplexDim": 3, "coeff": 2}
    return G(gid, "Rips and Ripser", size, f"{n}x{n} distance matrix of the same torus, edge length <= {thr}, dim <= 3",
             {"dm": dm}, {**prm, "n": n}, [
                 pair("computeRipsComplexFromDistanceMatrix", "gudhi.rips_dm.filtration", "complex"),
                 pair("computeRipsComplexFromDistanceMatrix:typed", "gudhi.rips_dm.filtration", "complex", note=TYPED_FLAT),
                 pair("computeRipsComplexFromDistanceMatrixManual", "gudhi.rips_dm.filtration", "complex", api="old"),
             ])


def ripser_group(gid, size, n, points):
    prm = {"dim": 3, "maxDim": 1, "coeff": 2, "n": n}
    return G(gid, "Rips and Ripser", size, f"{n}-point noisy torus in R^3, complete Rips (no threshold), H0-H1",
             {"points": points}, prm, [
                 pair("computeRipsPersistenceRipser", "ripser.points", "diagram", "f32"),
                 pair("computeRipsPersistenceRipser", "gudhi.ripspers.points", "diagram", "f32"),
                 pair("computeRipsPersistence", "ripser.points", "diagram", "f32", api="routed"),
                 pair("computeRipsPersistence", "gudhi.ripspers.points", "diagram", "f64", api="routed"),
                 pair("computeRipsPersistence:typed", "ripser.points", "diagram", "f32", api="routed", note=TYPED),
                 pair("computeRipsPersistence:typed", "gudhi.ripspers.points", "diagram", "f64", api="routed", note=TYPED),
                 pair("computeRipsPersistenceRipserWithRepresentatives", "ripser.points.cocycles", "diagram", "f32",
                      note="ours returns cycles (homology), ripser.py cocycles (cohomology)"),
                 pair("computeRipsPersistenceWithRepresentatives", "ripser.points.cocycles", "diagram", "f32",
                      note=REPS_CYCLES),
                 pair("computeRipsPersistenceWithRepresentatives:cocycles", "ripser.points.cocycles", "diagram", "f32",
                      note=REPS_COCYCLES),
                 pair("rustRipsPersistence", "ripser.points", "diagram", "f32"),
                 pair("rustRipsPersistence", "gudhi.ripspers.points", "diagram", "f64"),
             ])


def ripser_dm_group(gid, size, n, dm):
    prm = {"dim": 3, "maxDim": 1, "coeff": 2, "n": n}
    return G(gid, "Rips and Ripser", size, f"{n}x{n} distance matrix of the same torus, complete Rips, H0-H1",
             {"dm": dm}, prm, [
                 pair("computeRipsPersistenceRipserFromDistanceMatrix", "ripser.dm", "diagram", "f32"),
                 pair("computeRipsPersistenceRipserFromDistanceMatrix", "gudhi.ripspers.dm", "diagram", "f32"),
                 pair("computeRipsPersistenceFromDistanceMatrix", "ripser.dm", "diagram", "f32", api="routed"),
                 pair("computeRipsPersistenceFromDistanceMatrix", "gudhi.ripspers.dm", "diagram", "f64", api="routed"),
                 pair("computeRipsPersistenceFromDistanceMatrix:typed", "ripser.dm", "diagram", "f32", api="routed", note=TYPED),
                 pair("computeRipsPersistenceFromDistanceMatrix:typed", "gudhi.ripspers.dm", "diagram", "f64", api="routed", note=TYPED),
                 pair("computeRipsPersistenceRipserWithRepresentativesFromDistanceMatrix", "ripser.dm.cocycles", "diagram", "f32",
                      note="ours returns cycles (homology), ripser.py cocycles (cohomology)"),
                 pair("computeRipsPersistenceWithRepresentativesFromDistanceMatrix", "ripser.dm.cocycles", "diagram", "f32",
                      note=REPS_CYCLES),
                 pair("computeRipsPersistenceWithRepresentativesFromDistanceMatrix:cocycles", "ripser.dm.cocycles", "diagram",
                      "f32", note=REPS_COCYCLES),
                 pair("rustRipsPersistenceFromDistanceMatrix", "ripser.dm", "diagram", "f32"),
                 pair("rustRipsPersistenceFromDistanceMatrix", "gudhi.ripspers.dm", "diagram", "f64"),
             ])


def rips_thr_group(gid, size, n, thr, points):
    """Rips persistence with a threshold, H0-H2 (routed API: computeRipsPersistence(pts, d, k - 1, r)
    replaces the diagram of computeRipsComplexPersistence(pts, d, r, k))."""
    prm = {"dim": 3, "maxDim": 2, "thr": thr, "maxSimplexDim": 3, "coeff": 2}
    tree = "GUDHI's simplex tree also reports H3 (never-dying classes of the truncated complex); H0-H2 compared"
    prs = []
    for ours in ("computeRipsPersistence", "computeRipsPersistence:typed"):
        extra = {"note": TYPED} if ours.endswith("typed") else {}
        prs += [
            pair(ours, "gudhi.ripspers.points", "diagram", "f64", api="routed", **extra),
            pair(ours, "ripser.points", "diagram", "f32", api="routed", **extra),
            pair(ours, "gudhi.rips.persistence", "diagram", "f64", dims=[0, 1, 2], api="routed", note=tree),
        ]
    return G(gid, "Rips and Ripser", size, f"{n}-point noisy torus in R^3, edge length <= {thr}, H0-H2",
             {"points": points}, prm, prs)


def alpha_group(gid, size, n, points):
    prs = []
    for prec in ("fast", "safe"):
        prs += [
            pair("computeWeightedAlphaComplex", f"gudhi.alpha.{prec}.filtration", "complex"),
            pair("computeWeightedAlphaComplex:typed", f"gudhi.alpha.{prec}.filtration", "complex", note=TYPED_FLAT),
            pair("computeWeightedAlphaComplexFlat", f"gudhi.alpha.{prec}.filtration", "complex"),
            pair("buildWeightedAlphaComplexHandle", f"gudhi.alpha.{prec}.tree", "complex"),
            pair("computeWeightedAlphaPipeline", f"gudhi.alpha.{prec}.persistence", "diagram"),
            pair("computeAlphaComplexPersistence", f"gudhi.alpha.{prec}.filtration+persistence", "complex+diagram", api="old"),
            pair("computeWeightedAlphaPipeline:withSimplices", f"gudhi.alpha.{prec}.filtration+persistence", "complex+diagram",
                 api="routed", note=REPLACES_ACP),
        ]
    return G(gid, "Alpha complexes", size, f"{n} uniform points in [0,1]^3 (weights 0 / unweighted)",
             {"points": points}, {"coeff": 2}, prs)


def cech_group(gid, size, n, r, points):
    return G(gid, "Simplicial complexes", size, f"{n}-point noisy torus in R^3, radius <= {r}, simplices up to dim 3",
             {"points": points}, {"dim": 3, "maxRadius": r, "maxSimplexDim": 3, "coeff": 2}, [
                 pair("computeCechComplex", "gudhi.dcech.filtration", "complex", note=DIFF_COMPLEX, same_complex=False),
                 pair("computeCechComplex:typed", "gudhi.dcech.filtration", "complex", note=DIFF_COMPLEX + "; " + TYPED_INTEGRATED,
                      same_complex=False),
                 pair("computeCechComplexFlat", "gudhi.dcech.filtration", "complex", note=DIFF_COMPLEX, same_complex=False),
                 pair("buildCechComplexHandle", "gudhi.dcech.tree", "complex", api="old", note=DIFF_COMPLEX, same_complex=False),
                 pair("buildCechComplexHandle", "gudhi.dcech.tree", "complex", api="routed", note=CECH_HANDLE),
                 pair("computeCechPipeline", "gudhi.dcech.persistence", "diagram", dims=[0, 1, 2], note=CECH_PIPELINE),
                 # Delaunay-Cech (feat/delaunay-cech): GUDHI's DelaunayCechComplex is the same complex
                 pair("computeDelaunayCechComplex", "gudhi.dcech.filtration", "complex"),
                 pair("computeDelaunayCechComplex:typed", "gudhi.dcech.filtration", "complex", note=TYPED),
                 pair("buildDelaunayCechComplexHandle", "gudhi.dcech.tree", "complex"),
                 pair("computeDelaunayCechPipeline", "gudhi.dcech.persistence", "diagram"),
             ])


def witness_group(gid, size, n, L, a2, points):
    return G(gid, "Simplicial complexes", size,
             f"{n} uniform points in [0,1]^3 as witnesses, {L} farthest-point landmarks, alpha^2 <= {a2}",
             {"points": points}, {"dim": 3, "landmarks": L, "maxAlphaSquare": a2, "maxSimplexDim": 3}, [
                 pair("computeEuclideanWitnessComplex", "gudhi.witness.filtration", "complex"),
                 # (from feat/witness-voc's run) the Float64Array form, and the object list built inside the timer
                 pair("computeEuclideanWitnessComplex:typed", "gudhi.witness.filtration", "complex", note=TYPED),
                 pair("computeEuclideanWitnessComplex:objects", "gudhi.witness.filtration", "complex", like=False,
                      note="the same call with its object list built inside the timer (`.simplices`; materialize() "
                           "on the integrated API): timed for reference, not counted"),
             ])


def persistence_group(gid, size, n, cname, grid):
    """Persistence of a given complex, Betti numbers, Betti curve."""
    c = P[cname]
    return G(gid, "Persistent homology and persistence representations", size,
             f"Rips complex of the {n}-point torus ({c['num_simplices']:,} simplices, dim <= 3), given as input",
             {"complex": cname, "grid": grid}, {"coeff": 2, "value": c["betti_value"]}, [
                 pair("computePersistence", "gudhi.st.persistence", "diagram"),
                 pair("computePersistenceFlat", "gudhi.st.persistence", "diagram"),
                 pair("computeBettiNumbers", "gudhi.st.betti", "ints", "exact"),
                 pair("computeBettiCurve", "gudhi.st.betticurve", "array", "exact"),
             ])


def landscape_group(gid, size, n, diagram, grid, lp):
    return G(gid, "Persistent homology and persistence representations", size,
             f"{n}-pair diagram, level {lp['level']} at {lp['points']} points of [0,1]",
             {"diagram": diagram, "grid": grid}, {"level": lp["level"]}, [
                 pair("computePersistenceLandscape", "gudhi.landscape", "array", "f64", py_scale=1 / math.sqrt(2),
                      note="GUDHI's values are sqrt(2) x the tent function; divided out"),
                 pair("computePersistenceLandscape", "persim.landscape", "array", "grid",
                      note="persim snaps each pair to the nearest grid point, which moves a tent by at most half a grid step: that is the tolerance"),
             ])


def image_group(gid, size, n, diagram, ip):
    s = ip["sigma"]
    W, H = ip["resolution"]
    dx = (ip["bounds"][1] - ip["bounds"][0]) / W
    return G(gid, "Persistent homology and persistence representations", size,
             f"{n}-pair diagram, {W}x{H} image of [0,1]^2 (birth, persistence), sigma {s}, weight = persistence",
             {"diagram": diagram}, ip, [
                 pair("computePersistenceImage", "gudhi.image", "array", "f64", py_scale=2 * math.pi * s * s,
                      note="GUDHI normalizes the Gaussian by 1/(2 pi sigma^2); multiplied back"),
                 pair("computePersistenceImage", "persim.image", "array", "approx", py_scale=2 * math.pi * s * s / (dx * dx),
                      note="persim integrates the Gaussian over each pixel; ours samples it at the pixel centre"),
             ])


def wasserstein_pairs(greedy):
    """feat/fast-alpha: ours is Hera at 1%, like GUDHI's hera call. Engine routing: ours is exact, so
    POT's exact solver and Hera at 1e-6 are the like-for-like counterparts; Hera at 1% is kept for
    reference (a coarser precision class), not counted."""
    hera1 = "Hera at its default 1% bound, a coarser precision class than the exact solver; timed for reference, not counted"
    out = []
    for f, sfx in (("computeWassersteinDistance", ""), ("computeWassersteinDistanceForDimension", ".dim1")):
        out += [
            pair(f, f"hera.wasserstein{sfx}", "scalar", "hera", ref=f"pot.wasserstein{sfx}", api="old"),
            pair(f, f"pot.wasserstein{sfx}", "scalar", "hera", ref=f"pot.wasserstein{sfx}", api="old"),
            pair(f, f"pot.wasserstein{sfx}", "scalar", "f64", api="routed"),
            pair(f, f"hera.wasserstein.tight{sfx}", "scalar", "tight", api="routed"),
            pair(f, f"hera.wasserstein{sfx}", "scalar", "within1pc", api="routed", like=False, note=hera1),
        ]
    out += [
        pair("computeWassersteinDistanceGreedy", "hera.wasserstein", "scalar", "gap", ref="pot.wasserstein", note=greedy),
        pair("computeWassersteinDistanceForDimensionGreedy", "hera.wasserstein.dim1", "scalar", "gap",
             ref="pot.wasserstein.dim1", note=greedy),
    ]
    return out


GREEDY = "greedy is a different, one-sided algorithm (not optimal transport); the gap to the exact distance is shown"
# persim's bottleneck is roughly cubic: measured 9.1 s at 500 pairs, 31 s at 1,000 and 100 s at
# 2,000 on this machine, so it is run up to 500 pairs (S/L: on the 200-pair inputs only).
PERSIM_BOTTLENECK_MAX = 500


def bottleneck_group(gid, size, n, a, b, persim):
    return G(gid, "Distances between diagrams", size, f"two {n}-pair diagrams (half H0, half H1), all pairs / H1 only",
             {"a": a, "b": b}, {"dimension": 1}, [
                 pair("computeBottleneckDistance", "gudhi.bottleneck", "scalar"),
                 pair("computeBottleneckDistance", "hera.bottleneck", "scalar"),
                 pair("computeBottleneckDistanceForDimension", "gudhi.bottleneck.dim1", "scalar"),
                 pair("computeBottleneckDistanceForDimension", "hera.bottleneck.dim1", "scalar"),
             ] + ([
                 pair("computeBottleneckDistance", "persim.bottleneck", "scalar"),
                 pair("computeBottleneckDistanceForDimension", "persim.bottleneck.dim1", "scalar"),
             ] if persim else []))


def wasserstein_group(gid, size, n, a, b):
    return G(gid, "Distances between diagrams", size, f"two {n:,}-pair diagrams, q = 2, L-infinity ground metric, all pairs / H1 only"
             if n == 4000 else f"two {n}-pair diagrams, q = 2, L-infinity ground metric, all pairs / H1 only",
             {"a": a, "b": b}, {"dimension": 1, "q": 2, "delta": 0.01, "delta_tight": 1e-6}, wasserstein_pairs(GREEDY))


CRIPSER = "CubicalRipser starts a second thread internally (std::thread in its binary), out of reach of the thread variables; see the thread check under Run"
CELLS_NOTE = "ours also returns the cells in filtration order; GUDHI returns grid order"


def cubical_cells_2d_group(gid, size, s2, grid):
    return G(gid, "Cubical complexes", size, f"{s2}x{s2} smooth image, all cells", {"grid": grid}, {"shape": [s2, s2]}, [
        pair("computeCubicalComplex2D", "gudhi.cubical.cells", "complex", "exact", note=CELLS_NOTE),
        pair("computeCubicalComplex2D:typed", "gudhi.cubical.cells", "complex", "exact", note=TYPED_FLAT),
    ])


def cubical_cells_3d_group(gid, size, s3, grid):
    return G(gid, "Cubical complexes", size, f"{s3}^3 smooth volume, all cells", {"grid": grid}, {"shape": [s3, s3, s3]}, [
        pair("computeCubicalComplex", "gudhi.cubical.cells", "complex", "exact", note=CELLS_NOTE),
        pair("computeCubicalComplex3D", "gudhi.cubical.cells", "complex", "exact", note=CELLS_NOTE),
        pair("computeCubicalComplex:typed", "gudhi.cubical.cells", "complex", "exact", note=TYPED_FLAT),
        pair("computeCubicalComplex3D:typed", "gudhi.cubical.cells", "complex", "exact", note=TYPED_FLAT),
    ])


def cubical_T2d_group(gid, size, s2, grid):
    return G(gid, "Cubical complexes", size, f"{s2}x{s2} smooth image, T-construction (values on pixels)",
             {"grid": grid}, {"shape": [s2, s2], "coeff": 2}, [
                 pair("computeCubicalPersistence2D", "gudhi.cubical.T", "diagram", "exact"),
                 pair("computeCubicalPersistence2D", "tcripser.T", "diagram", "exact", note=CRIPSER),
                 pair("computeCubicalPersistence2D:typed", "gudhi.cubical.T", "diagram", "exact", api="routed", note=TYPED),
                 pair("computeCubicalPersistence2D:typed", "tcripser.T", "diagram", "exact", api="routed", note=TYPED),
                 pair("rustCubicalPersistence2D:T", "gudhi.cubical.T", "diagram", "exact"),
                 pair("rustCubicalPersistence2D:T", "tcripser.T", "diagram", "exact", note=CRIPSER),
             ])


def cubical_V2d_group(gid, size, s2, grid):
    return G(gid, "Cubical complexes", size, f"{s2}x{s2} smooth image, V-construction (values on vertices)",
             {"grid": grid}, {"shape": [s2, s2], "coeff": 2}, [
                 pair("computeCubicalPersistenceFromVertices2D", "gudhi.cubical.V", "diagram", "exact"),
                 pair("computeCubicalPersistenceFromVertices2D", "cripser.V", "diagram", "exact", note=CRIPSER),
                 pair("computeCubicalPersistenceFromVertices2D:typed", "gudhi.cubical.V", "diagram", "exact", api="routed", note=TYPED),
                 pair("computeCubicalPersistenceFromVertices2D:typed", "cripser.V", "diagram", "exact", api="routed", note=TYPED),
                 pair("computeCubicalPersistenceFromVertices2DFlat", "gudhi.cubical.V", "diagram", "exact"),
                 pair("computeCubicalPersistenceFromVertices2DFlat", "cripser.V", "diagram", "exact", note=CRIPSER),
                 pair("rustCubicalPersistence2D:V", "gudhi.cubical.V", "diagram", "exact"),
                 pair("rustCubicalPersistence2D:V", "cripser.V", "diagram", "exact", note=CRIPSER),
             ])


def cubical_T3d_group(gid, size, s3, grid):
    return G(gid, "Cubical complexes", size, f"{s3}^3 smooth volume, T-construction",
             {"grid": grid}, {"shape": [s3, s3, s3], "coeff": 2}, [
                 pair("computeCubicalPersistence", "gudhi.cubical.T", "diagram", "exact"),
                 pair("computeCubicalPersistence", "tcripser.T", "diagram", "exact", note=CRIPSER),
                 pair("computeCubicalPersistence:typed", "gudhi.cubical.T", "diagram", "exact", api="routed", note=TYPED),
                 pair("computeCubicalPersistence:typed", "tcripser.T", "diagram", "exact", api="routed", note=TYPED),
                 pair("computeCubicalPersistenceFlat", "gudhi.cubical.T", "diagram", "exact"),
                 pair("computeCubicalPersistenceFlat", "tcripser.T", "diagram", "exact", note=CRIPSER),
                 pair("rustCubicalPersistence3D", "gudhi.cubical.T", "diagram", "exact"),
                 pair("rustCubicalPersistence3D", "tcripser.T", "diagram", "exact", note=CRIPSER),
             ])


def zigzag_group(gid, size, zname, z):
    return G(gid, "Zigzag persistence", size,
             f"sliding-window Rips zigzag: {z['points']}-point noisy circle, r = {z['rips_radius']}, window {z['window']}, "
             f"{z['num_ops']:,} operations ({z['max_live_cells']:,} live cells at most)",
             {"zigzag": zname}, {}, [
                 pair("computeZigzagPersistence", "dionysus.zigzag", "bars", "exact", map="index"),
                 pair("computeZigzagPersistenceFast", "dionysus.zigzag", "bars", "exact", map="index"),
                 pair("computeFilteredZigzagPersistence", "dionysus.zigzag", "bars", "exact", map="filtration"),
                 pair("computeFilteredZigzagPersistenceFast", "dionysus.zigzag", "bars", "exact", map="filtration"),
             ])


def kfold_group(gid, size, n, points):
    note = "rhomboidtiling is the C++/CGAL reference (no Python counterpart exists); it builds orders 1..k and writes them as text"
    return G(gid, "k-fold cover (multicover)", size, f"{n} uniform points in [-1,1]^3, k = 3",
             {"points": points}, {"k": 3, "coeff": 2}, [
                 pair("computeKFoldCoverComplex", "rhomboid.fslices", "kfold", "f64", note=note),
                 pair("computeKFoldCoverComplexFlat", "rhomboid.fslices", "kfold", "f64", note=note),
                 pair("computeKFoldCoverComplex:typed", "rhomboid.fslices", "kfold", "f64", note=note + "; " + TYPED_INTEGRATED),
                 pair("buildKFoldCoverComplexHandle", "rhomboid.fslices", "kfold", "f64", note=note),
                 pair("computeKFoldCoverPipeline", "rhomboid.fslices", "kfold", "f64",
                      note=note + "; ours also computes persistence"),
             ])


def voc_group(gid, size, n, points, v):
    note = "points in, cycles out on both sides: ours times computeWeightedAlphaComplex + the VOC call"
    typed_note = ("points in, cycles out on both sides: ours takes the points as a Float64Array [x, y, z, 0]* and times "
                  "computeWeightedAlphaComplex + the VOC call on its typed arrays (integrated API)")
    pairs_ = [
        pair("computeVolumeOptimalCyclesMergeTree", "homcloud.phtrees.all", "voc", note=note),
        pair("computeVolumeOptimalCycle", "homcloud.phtrees.one", "voc", note=note),
        pair("computeVolumeOptimalCycle", "homcloud.lp.one", "voc", note=note + "; HomCloud solves an LP here"),
        pair("computeVolumeOptimalCyclesMergeTree:typed", "homcloud.phtrees.all", "voc", api="voc-typed-out", note=typed_note),
        pair("computeVolumeOptimalCycle:typed", "homcloud.phtrees.one", "voc", api="voc-typed-out", note=typed_note),
        pair("computeVolumeOptimalCycle:typed", "homcloud.lp.one", "voc", api="voc-typed-out",
             note=typed_note + "; HomCloud solves an LP here"),
    ]
    return G(gid, "Volume-optimal cycles", size,
             f"{n} uniform points in [0,1]^3, alpha filtration, H2 ({v['num_h2_pairs']:,} pairs); single pair = the most persistent",
             {"points": points}, {"birth": v["birth"], "death": v["death"]}, pairs_,
             ours_only=["computeVolumeOptimalCyclesMergeTree:complexIn", "computeVolumeOptimalCycle:complexIn"])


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

# The exact solver of the routed build refuses more than 2^24 arcs (4,095 points a side), so the
# 5,000-pair rows above fail there by design; this is the largest round size it takes.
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
    if r["n"] != 5000:  # above 4,095 points a side the exact solver refuses by design (S/L row L)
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
    **{f: ELLIPSOID_RIPS for f in ("computeEllipsoidRipsComplex", "computeEllipsoidRipsComplexFlat",
                                   "computeEllipsoidRipsPipeline", "buildEllipsoidRipsComplexHandle")},
    "computeEllipsoidGeometry": ("returns the ellipsoids the ellipsoid complexes fit, for rendering; no Python library "
                                 "exposes this step (the reference code above fits the same matrices internally)"),
    **{f: ELLIPSOID_CECH for f in ("computeEllipsoidCechComplex", "computeEllipsoidCechComplexFlat",
                                   "computeEllipsoidCechPipeline", "buildEllipsoidCechComplexHandle")},
    **{f: WING for f in ("computeWingComplex", "computeWingComplexFlat", "computeWingPipeline",
                         "buildWingComplexHandle", "computeWingGeometry")},
    **{f: BOX for f in ("computeBoxFiltration", "computeBoxFiltrationFlat", "computeBoxFiltrationPipeline",
                        "buildBoxFiltrationHandle")},
    "complexHandleCount": "bookkeeping for wasm-heap handles (leak checks); nothing to compute",
    "initialize": "module lifecycle: compiles and instantiates the wasm module (time reported under Run)",
    "isInitialized": "module lifecycle flag; nothing to compute",
    "dispose": "module lifecycle teardown; nothing to compute",
    "initRustCore": "Rust core lifecycle: loads its wasm module (time reported under Run)",
    "isRustCoreReady": "Rust core lifecycle flag; nothing to compute",
    "rustCoreVersion": "version string; nothing to compute",
    "flatPairsToPersistenceResult": "reshapes a flat pair array into the PersistenceResult object; no computation to compare",
}


# ---------------------------------------------------------------------------
# the plan for one build
# ---------------------------------------------------------------------------
def is_routed(public):
    return "computeRipsPersistence" in set((public or {}).get("classMethods", []))


def plan(public, groups=None):
    """The groups and pairs that apply to the build whose public functions are `public`
    (the `public` reply of js_worker.mjs, also stored in every results JSON). `groups`:
    the S/L plan (GROUPS_ALL, the default) or the size sweeps (SWEEP_GROUPS)."""
    have = set(public.get("classMethods", [])) | set(public.get("rustCore", []))
    api = "routed" if is_routed(public) else "old"
    features = set(public.get("features", []))
    out = []
    for g in (GROUPS_ALL if groups is None else groups):
        pairs = [p for p in g["pairs"] if (p.get("api") in (None, api) or p.get("api") in features)
                 and p["ours"].split(":")[0] in have]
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
