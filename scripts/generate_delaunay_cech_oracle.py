#!/usr/bin/env python3
"""GUDHI DelaunayCechComplex diagrams for test/delaunay_cech.test.mjs.

    python scripts/generate_delaunay_cech_oracle.py [output.json]

Never runs our implementation. Writes test/fixtures/delaunay_cech/gudhi_oracle.json
(the Node test reads that file and needs no Python). Needs gudhi 3.12 and numpy.

For every input: GUDHI `DelaunayCechComplex(points, precision=P)`
`.create_simplex_tree(max_alpha_square=r^2, output_squared_values=False)`
(filtration values are radii, as ours are; the cutoff argument is a squared
radius), then `compute_persistence(homology_coeff_field=p,
persistence_dim_max=True)` (min_persistence 0: zero-length pairs dropped, as
ours are) and the intervals of every dimension. P is 'exact' (CGAL Epeck_d,
exact triangulation and exactly computed enclosing balls, rounded once) and
'fast' (Epick_d: exact predicates, double constructions; the mode the
python-comparison benchmark times). Small inputs also record the 'exact'
complex itself: every simplex with its value.

Inputs are generated here from fixed seeds and stored in the fixture, so both
sides read the same bytes (JSON floats round-trip exactly). `torus_200` is the
`torus3d_200` input of benchmarks/python_comparison (gen_inputs.py, seed
20261005), the 200-point case the benchmark measured.
"""
import json
import math
import sys
from pathlib import Path

import gudhi
import numpy as np

OUT = Path(sys.argv[1]) if len(sys.argv) > 1 else (
    Path(__file__).resolve().parent.parent / "test" / "fixtures" / "delaunay_cech" / "gudhi_oracle.json")
FIELDS = (2, 3, 5)
PRECISIONS = ("exact", "fast")


def torus(rng, n, R=1.0, r=0.4, noise=0.02):
    # Verbatim from benchmarks/python_comparison/gen_inputs.py.
    u = rng.random(n) * 2 * np.pi
    v = rng.random(n) * 2 * np.pi
    p = np.stack([(R + r * np.cos(v)) * np.cos(u), (R + r * np.cos(v)) * np.sin(u), r * np.sin(v)], 1)
    return p + noise * rng.normal(size=p.shape)


def benchmark_torus_200():
    rng = np.random.default_rng(20261005)
    return torus(rng, 200)  # the first draw of gen_inputs.py is torus3d_200


def cases():
    out = []

    def add(name, pts, radii, record_complex=False, note=""):
        pts = np.asarray(pts, dtype=np.float64)
        out.append({"name": name, "points": pts, "radii": radii, "record_complex": record_complex, "note": note})

    rng = np.random.default_rng(1005)
    add("uniform_2d_60", rng.random((60, 2)), [0.15, math.inf], record_complex=True)
    add("uniform_2d_300", rng.random((300, 2)), [0.05, 0.1])
    t = rng.random(90) * 2 * np.pi
    add("noisy_circle_2d_90", np.stack([np.cos(t), np.sin(t)], 1) + 0.05 * rng.normal(size=(90, 2)), [0.4])
    add("uniform_3d_40", rng.random((40, 3)), [0.25, math.inf], record_complex=True)
    add("uniform_3d_150", rng.random((150, 3)), [0.12, 0.3])
    s = rng.normal(size=(120, 3))
    add("noisy_sphere_3d_120", s / np.linalg.norm(s, axis=1, keepdims=True) + 0.03 * rng.normal(size=(120, 3)), [0.5])
    add("torus_200", benchmark_torus_200(), [0.35], note="benchmarks/python_comparison torus3d_200")
    # degenerate inputs (CGAL perturbs symbolically too)
    add("integer_grid_2d_6x6", [[i, j] for i in range(6) for j in range(6)], [1.0, math.inf], record_complex=True)
    add("integer_grid_3d_3x3x3", [[i, j, k] for i in range(3) for j in range(3) for k in range(3)], [1.0])
    c = np.arange(16) * 2 * np.pi / 16
    add("circle_16", np.stack([np.cos(c), np.sin(c)], 1), [math.inf], note="cospherical up to rounding")
    d = rng.random((30, 3))
    add("duplicates_3d_30_plus_6", np.concatenate([d, d[::5]]), [0.3])
    x = rng.random(25)
    add("collinear_2d_25", np.stack([x, 0.3 * x - 0.2], 1), [0.2])
    a, b = rng.random(40), rng.random(40)
    add("coplanar_3d_40", np.stack([a, b, 0.3 * a - 0.2 * b + 0.5], 1), [0.3])
    return out


def intervals(st, field):
    st.compute_persistence(homology_coeff_field=field, persistence_dim_max=True)
    pairs = []
    for dim in range(st.dimension() + 1):
        for birth, death in st.persistence_intervals_in_dimension(dim):
            pairs.append([dim, float(birth), None if math.isinf(death) else float(death)])
    pairs.sort(key=lambda p: (p[0], p[1], math.inf if p[2] is None else p[2]))
    return pairs


def main():
    fixture = {
        "generator": "scripts/generate_delaunay_cech_oracle.py",
        "gudhi": gudhi.__version__,
        "numpy": np.__version__,
        "call": "DelaunayCechComplex(points, precision=P).create_simplex_tree(max_alpha_square=r**2, "
                "output_squared_values=False); compute_persistence(homology_coeff_field=p, "
                "persistence_dim_max=True)",
        "fields": list(FIELDS),
        "precisions": list(PRECISIONS),
        "cases": [],
    }
    for c in cases():
        pts = c["points"]
        for r in c["radii"]:
            entry = {
                "name": c["name"],
                "note": c["note"],
                "dimension": int(pts.shape[1]),
                "points": [float(x) for x in pts.ravel()],
                "maxRadius": None if math.isinf(r) else r,
                "counts": {},
                "pairs": {},
            }
            for prec in PRECISIONS:
                dc = gudhi.DelaunayCechComplex(points=pts, precision=prec)
                st = dc.create_simplex_tree(max_alpha_square=r * r, output_squared_values=False)
                counts = [0] * (st.dimension() + 1)
                for simplex, _ in st.get_simplices():
                    counts[len(simplex) - 1] += 1
                entry["counts"][prec] = counts
                entry["pairs"][prec] = {str(p): intervals(st, p) for p in FIELDS}
                if prec == "exact" and c["record_complex"]:
                    entry["simplices"] = sorted(
                        [[sorted(int(v) for v in s), float(f)] for s, f in st.get_filtration()],
                        key=lambda e: (len(e[0]), e[0]))
            fixture["cases"].append(entry)
            print(f"{entry['name']} r={r}: counts {entry['counts']}", file=sys.stderr)
    OUT.parent.mkdir(parents=True, exist_ok=True)
    OUT.write_text(json.dumps(fixture, separators=(",", ":")) + "\n")
    print(f"wrote {OUT}", file=sys.stderr)


if __name__ == "__main__":
    main()
