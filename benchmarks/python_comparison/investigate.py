#!/usr/bin/env python3
"""The checks behind the "Disagreements, investigated" section of RESULTS.md.

Reads the per-run output files run_bench.py leaves in tmp/<label>/<group>/ and
compares them with an independent reference, outside any timer.

    python investigate.py alpha tmp/<label>/alpha.L 100000      (or a sweep group: alpha.n1000 1000)
        Every simplex of ours, GUDHI 'fast' and GUDHI 'safe' against GUDHI
        precision='exact' (same vertex sets, value by value), where the
        deviating simplices sit relative to the last finite death, and each
        diagram against the exact diagram (Z/2, persistence_dim_max=True).
    python investigate.py kfold tmp/<label>/kfold.L
        Our order-k mosaic vertex radii against geoo89/rhomboidtiling, which
        computes them with CGAL's exact-construction kernel and prints 17
        significant digits: how many exceed 1e-12 and the 3e-13 that
        WASM_HONESTY.md states, and at which radii.
"""
import json
import pathlib
import sys

import numpy as np

HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))


def rel_dev(a, b):
    d = np.abs(a - b)
    m = np.maximum(np.abs(a), np.abs(b))
    return np.where(m > 0, d / np.where(m > 0, m, 1.0), 0.0)


def keyed(rows):
    return rows[np.lexsort((rows[:, 4], rows[:, 3], rows[:, 2], rows[:, 1], rows[:, 0]))]


def alpha(tmpdir, n):
    import gudhi
    import run_bench
    tmpdir = pathlib.Path(tmpdir)
    X = np.fromfile(HERE / "data" / f"cube3d_{n}.bin").reshape(n, 3)
    st = gudhi.AlphaComplex(points=X, precision="exact").create_simplex_tree()
    fl = list(st.get_filtration())
    ex = np.full((len(fl), 6), -1.0)
    for i, (s, f) in enumerate(fl):
        ex[i, 0] = len(s) - 1
        ex[i, 1:1 + len(s)] = sorted(s)
        ex[i, 5] = f
    ex = keyed(ex)
    st.compute_persistence(homology_coeff_field=2, persistence_dim_max=True)
    dgm = np.array([(k, b, d) for k in range(4) for b, d in st.persistence_intervals_in_dimension(k)], dtype=float)
    last = float(np.max(dgm[np.isfinite(dgm[:, 2]), 2]))
    exact_file = tmpdir / "exact_diagram.bin"
    dgm.tofile(exact_file)
    out = {"n": n, "simplices": len(ex), "last_finite_death": last}
    h2x = dgm[(dgm[:, 0] == 2) & np.isfinite(dgm[:, 2])]
    px = np.sort(h2x[:, 2] - h2x[:, 1])
    out["exact"] = {"h2_finite_pairs": int(len(h2x)), "h2_pairs_above_threshold": int((px > 1e-12 * last).sum()),
                    "h2_shortest_persistences": [float(x) for x in px[:6]]}
    # ours: the Flat twin's file on the builds that had one, else the method's own (the typed-array API)
    ours_complex = next(f for f in ("js__computeWeightedAlphaComplexFlat__complex.bin",
                                    "js__computeWeightedAlphaComplex__complex.bin") if (tmpdir / f).exists())
    for name, cfile, dfile in (
            ("ours", ours_complex, "js__computeWeightedAlphaPipeline__diagram.bin"),
            ("gudhi_fast", "py__gudhi.alpha.fast.filtration__complex.bin", "py__gudhi.alpha.fast.persistence__diagram.bin"),
            ("gudhi_safe", "py__gudhi.alpha.safe.filtration__complex.bin", "py__gudhi.alpha.safe.persistence__diagram.bin")):
        C = keyed(np.fromfile(tmpdir / cfile).reshape(-1, 6))
        assert np.array_equal(C[:, :5], ex[:, :5]), f"{name}: simplices differ from the exact complex"
        r = rel_dev(C[:, 5], ex[:, 5])
        over = r > 1e-12
        inr = over & (ex[:, 5] <= last)
        D = np.fromfile(tmpdir / dfile).reshape(-1, 3)
        ok, detail = run_bench.compare_diagram({"file": str(tmpdir / dfile), "shape": list(D.shape)},
                                               {"file": str(exact_file), "shape": list(dgm.shape)}, "f64")
        h2 = D[(D[:, 0] == 2) & np.isfinite(D[:, 2])]
        pers = np.sort(h2[:, 2] - h2[:, 1])
        tabs = 1e-12 * last
        out.setdefault("count_threshold", tabs)
        out[name] = {"h2_finite_pairs": int(len(h2)), "h2_pairs_above_threshold": int((pers > tabs).sum()),
                     "h2_shortest_persistences": [float(x) for x in pers[:6]],
                     "values_over_1e-12": int(over.sum()), "max_rel": float(r.max()),
                     "smallest_deviating_value": float(ex[over, 5].min()) if over.any() else None,
                     "deviating_with_value_above_1": int((over & (ex[:, 5] > 1)).sum()),
                     "deviating_below_last_death": int(inr.sum()),
                     "max_rel_below_last_death": float(r[ex[:, 5] <= last].max()),
                     "diagram_vs_exact": {"agree": ok, "detail": detail}}
    print(json.dumps(out, indent=1))


def kfold(tmpdir):
    tmpdir = pathlib.Path(tmpdir)
    a = json.loads((tmpdir / "js__computeKFoldCoverComplexFlat__mosaic.json").read_text())
    b = json.loads((tmpdir / "py__rhomboid.fslices__mosaic.json").read_text())
    assert a["vertices"] == b["vertices"], "mosaic vertex sets differ"
    ra = np.array([float(x) for x in a["radii"]])
    rb = np.array([float(x) for x in b["radii"]])
    fin = np.isfinite(ra)
    r = rel_dev(ra[fin], rb[fin])
    v = rb[fin]
    med = float(np.median(v))
    worst = np.argsort(r)[::-1][:5]
    print(json.dumps({"vertices": len(ra), "finite": int(fin.sum()), "clamped_to_inf": int((~fin).sum()),
                      "median_squared_radius": med, "max_rel": float(r.max()),
                      "over_1e-12": int((r > 1e-12).sum()), "over_3e-13": int((r > 3e-13).sum()),
                      "over_1e-12_with_radius_below_median": int(((r > 1e-12) & (v < med)).sum()),
                      "max_rel_below_10x_median": float(r[v < 10 * med].max()),
                      "worst": [{"squared_radius": float(v[i]), "rel": float(r[i])} for i in worst]}, indent=1))


if __name__ == "__main__":
    if sys.argv[1] == "alpha":
        alpha(sys.argv[2], int(sys.argv[3]))
    elif sys.argv[1] == "kfold":
        kfold(sys.argv[2])
    else:
        sys.exit(__doc__)
