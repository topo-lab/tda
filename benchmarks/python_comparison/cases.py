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

# --- Rips, GUDHI simplex-tree builders -------------------------------------------
for size, n, thr in (("S", 200, 0.7), ("L", 2000, 0.3)):
    prm = {"dim": 3, "thr": thr, "maxSimplexDim": 3, "coeff": 2}
    GROUPS.append(G(f"rips_tree.{size}", "Rips and Ripser", size,
                    f"{n}-point noisy torus in R^3, edge length <= {thr}, simplices up to dim 3",
                    {"points": f"torus3d_{n}"}, prm, [
                        pair("computeRipsComplex", "gudhi.rips.filtration", "complex"),
                        pair("computeRipsComplex:typed", "gudhi.rips.filtration", "complex", note=TYPED_FLAT),
                        pair("computeRipsComplexManual", "gudhi.rips.filtration", "complex", api="old"),
                        pair("computeRipsComplexFlat", "gudhi.rips.filtration", "complex"),
                        pair("buildRipsComplexHandle", "gudhi.rips.tree", "complex"),
                        pair("computeRipsPipeline", "gudhi.rips.persistence", "diagram"),
                        pair("computeRipsComplexPersistence", "gudhi.rips.filtration+persistence", "complex+diagram", api="old"),
                        pair("computeRipsPipeline:withSimplices", "gudhi.rips.filtration+persistence", "complex+diagram",
                             api="routed", note=REPLACES_RCP),
                    ]))
    GROUPS.append(G(f"rips_tree_dm.{size}", "Rips and Ripser", size,
                    f"{n}x{n} distance matrix of the same torus, edge length <= {thr}, dim <= 3",
                    {"dm": f"dm_torus3d_{n}"}, {**prm, "n": n}, [
                        pair("computeRipsComplexFromDistanceMatrix", "gudhi.rips_dm.filtration", "complex"),
                        pair("computeRipsComplexFromDistanceMatrix:typed", "gudhi.rips_dm.filtration", "complex", note=TYPED_FLAT),
                        pair("computeRipsComplexFromDistanceMatrixManual", "gudhi.rips_dm.filtration", "complex", api="old"),
                    ]))

# --- complete Rips persistence (Ripser path, Rust core): no threshold anywhere -----
for size, n in (("S", 200), ("L", 1000)):
    prm = {"dim": 3, "maxDim": 1, "coeff": 2, "n": n}
    GROUPS.append(G(f"ripser.{size}", "Rips and Ripser", size,
                    f"{n}-point noisy torus in R^3, complete Rips (no threshold), H0-H1",
                    {"points": f"torus3d_{n}"}, prm, [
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
                    ]))
    GROUPS.append(G(f"ripser_dm.{size}", "Rips and Ripser", size,
                    f"{n}x{n} distance matrix of the same torus, complete Rips, H0-H1",
                    {"dm": f"dm_torus3d_{n}"}, prm, [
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
                    ]))

# --- Rips persistence with a threshold, H0-H2 (routed API: computeRipsPersistence(pts, d, k - 1, r)
# replaces the diagram of computeRipsComplexPersistence(pts, d, r, k)) ------------------------------
for size, n, thr in (("S", 200, 0.7), ("L", 2000, 0.3)):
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
    GROUPS.append(G(f"rips_thr.{size}", "Rips and Ripser", size,
                    f"{n}-point noisy torus in R^3, edge length <= {thr}, H0-H2", {"points": f"torus3d_{n}"}, prm, prs))

# --- alpha ----------------------------------------------------------------------------
for size, n in (("S", 300), ("L", 100000)):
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
    GROUPS.append(G(f"alpha.{size}", "Alpha complexes", size, f"{n} uniform points in [0,1]^3 (weights 0 / unweighted)",
                    {"points": f"cube3d_{n}"}, {"coeff": 2}, prs))

# --- Cech ----------------------------------------------------------------------------
for size, n, r in (("S", 200, 0.35), ("L", 2000, 0.15)):
    GROUPS.append(G(f"cech.{size}", "Simplicial complexes", size,
                    f"{n}-point noisy torus in R^3, radius <= {r}, simplices up to dim 3",
                    {"points": f"torus3d_{n}"}, {"dim": 3, "maxRadius": r, "maxSimplexDim": 3, "coeff": 2}, [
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
                    ]))

# --- witness ---------------------------------------------------------------------------
for size, n, L, a2 in (("S", 300, 30, 0.05), ("L", 10000, 300, 0.005)):
    GROUPS.append(G(f"witness.{size}", "Simplicial complexes", size,
                    f"{n} uniform points in [0,1]^3 as witnesses, {L} farthest-point landmarks, alpha^2 <= {a2}",
                    {"points": f"cube3d_{n}"}, {"dim": 3, "landmarks": L, "maxAlphaSquare": a2, "maxSimplexDim": 3}, [
                        pair("computeEuclideanWitnessComplex", "gudhi.witness.filtration", "complex"),
                        # (from feat/witness-voc's run) the Float64Array form, and the object list built inside the timer
                        pair("computeEuclideanWitnessComplex:typed", "gudhi.witness.filtration", "complex", note=TYPED),
                        pair("computeEuclideanWitnessComplex:objects", "gudhi.witness.filtration", "complex", like=False,
                             note="the same call with its object list built inside the timer (`.simplices`; materialize() "
                                  "on the integrated API): timed for reference, not counted"),
                    ]))

# --- persistence of a given complex, Betti numbers, Betti curve -----------------------------
for size, n in (("S", 200), ("L", 2000)):
    c = P[f"ripscplx_{n}"]
    GROUPS.append(G(f"persistence.{size}", "Persistent homology and persistence representations", size,
                    f"Rips complex of the {n}-point torus ({c['num_simplices']:,} simplices, dim <= 3), given as input",
                    {"complex": f"ripscplx_{n}", "grid": f"bettigrid_{n}"},
                    {"coeff": 2, "value": c["betti_value"]}, [
                        pair("computePersistence", "gudhi.st.persistence", "diagram"),
                        pair("computePersistenceFlat", "gudhi.st.persistence", "diagram"),
                        pair("computeBettiNumbers", "gudhi.st.betti", "ints", "exact"),
                        pair("computeBettiCurve", "gudhi.st.betticurve", "array", "exact"),
                    ]))

# --- representations -------------------------------------------------------------------------
for size, n in (("S", 200), ("L", 10000)):
    lp, ip = P[f"landscape_{size}"], P[f"image_{size}"]
    GROUPS.append(G(f"landscape.{size}", "Persistent homology and persistence representations", size,
                    f"{n}-pair diagram, level {lp['level']} at {lp['points']} points of [0,1]",
                    {"diagram": f"dgm_rep_{size}", "grid": f"landgrid_{size}"}, {"level": lp["level"]}, [
                        pair("computePersistenceLandscape", "gudhi.landscape", "array", "f64", py_scale=1 / math.sqrt(2),
                             note="GUDHI's values are sqrt(2) x the tent function; divided out"),
                        pair("computePersistenceLandscape", "persim.landscape", "array", "grid",
                             note="persim snaps each pair to the nearest grid point, which moves a tent by at most half a grid step: that is the tolerance"),
                    ]))
    s = ip["sigma"]
    W, H = ip["resolution"]
    dx = (ip["bounds"][1] - ip["bounds"][0]) / W
    GROUPS.append(G(f"image.{size}", "Persistent homology and persistence representations", size,
                    f"{n}-pair diagram, {W}x{H} image of [0,1]^2 (birth, persistence), sigma {s}, weight = persistence",
                    {"diagram": f"dgm_rep_{size}"}, ip, [
                        pair("computePersistenceImage", "gudhi.image", "array", "f64", py_scale=2 * math.pi * s * s,
                             note="GUDHI normalizes the Gaussian by 1/(2 pi sigma^2); multiplied back"),
                        pair("computePersistenceImage", "persim.image", "array", "approx", py_scale=2 * math.pi * s * s / (dx * dx),
                             note="persim integrates the Gaussian over each pixel; ours samples it at the pixel centre"),
                    ]))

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


# --- distances --------------------------------------------------------------------------------
for size, n in (("S", 200), ("L", 5000)):
    data = {"a": f"dgm_dist_{size}_a", "b": f"dgm_dist_{size}_b"}
    GROUPS.append(G(f"bottleneck.{size}", "Distances between diagrams", size,
                    f"two {n}-pair diagrams (half H0, half H1), all pairs / H1 only",
                    data, {"dimension": 1}, [
                        pair("computeBottleneckDistance", "gudhi.bottleneck", "scalar"),
                        pair("computeBottleneckDistance", "hera.bottleneck", "scalar"),
                        pair("computeBottleneckDistanceForDimension", "gudhi.bottleneck.dim1", "scalar"),
                        pair("computeBottleneckDistanceForDimension", "hera.bottleneck.dim1", "scalar"),
                    ] + ([] if size == "L" else [
                        # persim's bottleneck is roughly cubic: measured 9.1 s at 500 pairs, 31 s at 1,000 and
                        # 100 s at 2,000 on this machine, so it is not run on the 5,000-pair inputs.
                        pair("computeBottleneckDistance", "persim.bottleneck", "scalar"),
                        pair("computeBottleneckDistanceForDimension", "persim.bottleneck.dim1", "scalar"),
                    ])))
    greedy = "greedy is a different, one-sided algorithm (not optimal transport); the gap to the exact distance is shown"
    GROUPS.append(G(f"wasserstein.{size}", "Distances between diagrams", size,
                    f"two {n}-pair diagrams, q = 2, L-infinity ground metric, all pairs / H1 only",
                    data, {"dimension": 1, "q": 2, "delta": 0.01, "delta_tight": 1e-6}, wasserstein_pairs(greedy)))


CRIPSER = "CubicalRipser starts a second thread internally (std::thread in its binary), out of reach of the thread variables; see the thread check under Run"

# The exact solver of the routed build refuses more than 2^24 arcs (4,095 points a side), so the
# 5,000-pair rows above fail there by design; this is the largest round size it takes.
GROUPS.append(G("wasserstein.L4000", "Distances between diagrams", "L4000",
                "two 4,000-pair diagrams, q = 2, L-infinity ground metric, all pairs / H1 only",
                {"a": "dgm_dist_L4000_a", "b": "dgm_dist_L4000_b"},
                {"dimension": 1, "q": 2, "delta": 0.01, "delta_tight": 1e-6},
                wasserstein_pairs("greedy is a different, one-sided algorithm (not optimal transport); the gap to the exact distance is shown")))

# --- cubical ------------------------------------------------------------------------------------
for size, s2, s3 in (("S", 64, 16), ("L", 512, 64)):
    GROUPS.append(G(f"cubical_cells_2d.{size}", "Cubical complexes", size, f"{s2}x{s2} smooth image, all cells",
                    {"grid": f"img2d_{s2}"}, {"shape": [s2, s2]}, [
                        pair("computeCubicalComplex2D", "gudhi.cubical.cells", "complex", "exact",
                             note="ours also returns the cells in filtration order; GUDHI returns grid order"),
                        pair("computeCubicalComplex2D:typed", "gudhi.cubical.cells", "complex", "exact", note=TYPED_FLAT),
                    ]))
    GROUPS.append(G(f"cubical_cells_3d.{size}", "Cubical complexes", size, f"{s3}^3 smooth volume, all cells",
                    {"grid": f"vol3d_{s3}"}, {"shape": [s3, s3, s3]}, [
                        pair("computeCubicalComplex", "gudhi.cubical.cells", "complex", "exact",
                             note="ours also returns the cells in filtration order; GUDHI returns grid order"),
                        pair("computeCubicalComplex3D", "gudhi.cubical.cells", "complex", "exact",
                             note="ours also returns the cells in filtration order; GUDHI returns grid order"),
                        pair("computeCubicalComplex:typed", "gudhi.cubical.cells", "complex", "exact", note=TYPED_FLAT),
                        pair("computeCubicalComplex3D:typed", "gudhi.cubical.cells", "complex", "exact", note=TYPED_FLAT),
                    ]))
for size, s2, s3 in (("S", 64, 16), ("L", 1024, 128)):
    GROUPS.append(G(f"cubical_T2d.{size}", "Cubical complexes", size, f"{s2}x{s2} smooth image, T-construction (values on pixels)",
                    {"grid": f"img2d_{s2}"}, {"shape": [s2, s2], "coeff": 2}, [
                        pair("computeCubicalPersistence2D", "gudhi.cubical.T", "diagram", "exact"),
                        pair("computeCubicalPersistence2D", "tcripser.T", "diagram", "exact", note=CRIPSER),
                        pair("computeCubicalPersistence2D:typed", "gudhi.cubical.T", "diagram", "exact", api="routed", note=TYPED),
                        pair("computeCubicalPersistence2D:typed", "tcripser.T", "diagram", "exact", api="routed", note=TYPED),
                        pair("rustCubicalPersistence2D:T", "gudhi.cubical.T", "diagram", "exact"),
                        pair("rustCubicalPersistence2D:T", "tcripser.T", "diagram", "exact", note=CRIPSER),
                    ]))
    GROUPS.append(G(f"cubical_V2d.{size}", "Cubical complexes", size, f"{s2}x{s2} smooth image, V-construction (values on vertices)",
                    {"grid": f"img2d_{s2}"}, {"shape": [s2, s2], "coeff": 2}, [
                        pair("computeCubicalPersistenceFromVertices2D", "gudhi.cubical.V", "diagram", "exact"),
                        pair("computeCubicalPersistenceFromVertices2D", "cripser.V", "diagram", "exact", note=CRIPSER),
                        pair("computeCubicalPersistenceFromVertices2D:typed", "gudhi.cubical.V", "diagram", "exact", api="routed", note=TYPED),
                        pair("computeCubicalPersistenceFromVertices2D:typed", "cripser.V", "diagram", "exact", api="routed", note=TYPED),
                        pair("computeCubicalPersistenceFromVertices2DFlat", "gudhi.cubical.V", "diagram", "exact"),
                        pair("computeCubicalPersistenceFromVertices2DFlat", "cripser.V", "diagram", "exact", note=CRIPSER),
                        pair("rustCubicalPersistence2D:V", "gudhi.cubical.V", "diagram", "exact"),
                        pair("rustCubicalPersistence2D:V", "cripser.V", "diagram", "exact", note=CRIPSER),
                    ]))
    GROUPS.append(G(f"cubical_T3d.{size}", "Cubical complexes", size, f"{s3}^3 smooth volume, T-construction",
                    {"grid": f"vol3d_{s3}"}, {"shape": [s3, s3, s3], "coeff": 2}, [
                        pair("computeCubicalPersistence", "gudhi.cubical.T", "diagram", "exact"),
                        pair("computeCubicalPersistence", "tcripser.T", "diagram", "exact", note=CRIPSER),
                        pair("computeCubicalPersistence:typed", "gudhi.cubical.T", "diagram", "exact", api="routed", note=TYPED),
                        pair("computeCubicalPersistence:typed", "tcripser.T", "diagram", "exact", api="routed", note=TYPED),
                        pair("computeCubicalPersistenceFlat", "gudhi.cubical.T", "diagram", "exact"),
                        pair("computeCubicalPersistenceFlat", "tcripser.T", "diagram", "exact", note=CRIPSER),
                        pair("rustCubicalPersistence3D", "gudhi.cubical.T", "diagram", "exact"),
                        pair("rustCubicalPersistence3D", "tcripser.T", "diagram", "exact", note=CRIPSER),
                    ]))

# --- zigzag ----------------------------------------------------------------------------------------
for size in ("S", "L"):
    z = P[f"zigzag_{size}"]
    GROUPS.append(G(f"zigzag.{size}", "Zigzag persistence", size,
                    f"sliding-window Rips zigzag: {z['points']}-point noisy circle, r = {z['rips_radius']}, window {z['window']}, "
                    f"{z['num_ops']:,} operations ({z['max_live_cells']:,} live cells at most)",
                    {"zigzag": f"zz_{size}"}, {}, [
                        pair("computeZigzagPersistence", "dionysus.zigzag", "bars", "exact", map="index"),
                        pair("computeZigzagPersistenceFast", "dionysus.zigzag", "bars", "exact", map="index"),
                        pair("computeFilteredZigzagPersistence", "dionysus.zigzag", "bars", "exact", map="filtration"),
                        pair("computeFilteredZigzagPersistenceFast", "dionysus.zigzag", "bars", "exact", map="filtration"),
                    ]))

# --- k-fold cover --------------------------------------------------------------------------------------
for size, n in (("S", 100), ("L", 1000)):
    note = "rhomboidtiling is the C++/CGAL reference (no Python counterpart exists); it builds orders 1..k and writes them as text"
    GROUPS.append(G(f"kfold.{size}", "k-fold cover (multicover)", size, f"{n} uniform points in [-1,1]^3, k = 3",
                    {"points": f"kfold3d_{n}"}, {"k": 3, "coeff": 2}, [
                        pair("computeKFoldCoverComplex", "rhomboid.fslices", "kfold", "f64", note=note),
                        pair("computeKFoldCoverComplexFlat", "rhomboid.fslices", "kfold", "f64", note=note),
                        pair("computeKFoldCoverComplex:typed", "rhomboid.fslices", "kfold", "f64", note=note + "; " + TYPED_INTEGRATED),
                        pair("buildKFoldCoverComplexHandle", "rhomboid.fslices", "kfold", "f64", note=note),
                        pair("computeKFoldCoverPipeline", "rhomboid.fslices", "kfold", "f64",
                             note=note + "; ours also computes persistence"),
                    ]))

# --- volume-optimal cycles ----------------------------------------------------------------------------
for size, n in (("S", 200), ("L", 5000)):
    v = P[f"voc_{n}"]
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
    GROUPS.append(G(f"voc.{size}", "Volume-optimal cycles", size,
                    f"{n} uniform points in [0,1]^3, alpha filtration, H2 ({v['num_h2_pairs']:,} pairs); single pair = the most persistent",
                    {"points": f"cube3d_{n}"}, {"birth": v["birth"], "death": v["death"]}, pairs_,
                    ours_only=["computeVolumeOptimalCyclesMergeTree:complexIn", "computeVolumeOptimalCycle:complexIn"]))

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
WING = "first public implementation (Weng-Zhao 2026); no other implementation exists to compare with"
BOX = ("first public implementation: the repository the paper advertises is deleted (WASM_HONESTY.md), "
       "so there is nothing to compare with")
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


def plan(public):
    """The groups and pairs that apply to the build whose public functions are `public`
    (the `public` reply of js_worker.mjs, also stored in every results JSON)."""
    have = set(public.get("classMethods", [])) | set(public.get("rustCore", []))
    api = "routed" if is_routed(public) else "old"
    features = set(public.get("features", []))
    out = []
    for g in GROUPS_ALL:
        pairs = [p for p in g["pairs"] if (p.get("api") in (None, api) or p.get("api") in features)
                 and p["ours"].split(":")[0] in have]
        ours_only = [o for o in g["ours_only"] if o.split(":")[0] in have]
        if not pairs:
            continue
        h = G(g["id"], g["family"], g["size"], g["label"], g["data"], g["params"], pairs, ours_only, g["py_data"])
        h["short"] = g["short"]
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
        return f"{P['zigzag_' + g['size']]['num_ops']:,} ops"
    return g["label"]


for _g in GROUPS:
    _g["short"] = _short(_g)
