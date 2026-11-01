#!/usr/bin/env python3
"""GUDHI weighted alpha complexes of points with repeated positions, for
test/repeated_positions.test.mjs.

    python scripts/generate_repeated_positions_oracle.py [output.json]

Never runs our implementation. Writes
test/fixtures/triangulation/gudhi_repeated_positions.json (the Node test reads
that file and needs no Python). Needs gudhi 3.12 and numpy.

Every input holds points at one position with different weights. A regular
triangulation uses the heaviest copy and hides the others; CGAL's (GUDHI's
`AlphaComplex(points, weights, precision='exact')`) does. Until 2026-10-15
tda-wasm triangulated with Geogram, which kept the copy its randomized order
inserted first, whatever the weights (research report 01, §1.3.1). No input
holds two copies of one weight: GUDHI keeps the last of equal copies, topolab TDA
the first, and both are regular triangulations.

For every input: the simplex tree's simplices as [vertices, value] (squared
radii; a vertex at minus its weight), and the intervals [dimension, birth,
death] (death null for infinity) of
`compute_persistence(homology_coeff_field=2, persistence_dim_max=True)`
(min_persistence 0: zero-length pairs dropped, as ours are). Inputs are
generated here from fixed seeds and stored in the fixture.
"""
import json
import sys
from pathlib import Path

import gudhi
import numpy as np

OUT = Path(sys.argv[1]) if len(sys.argv) > 1 else (
    Path(__file__).resolve().parent.parent / "test" / "fixtures" / "triangulation" / "gudhi_repeated_positions.json")


def case(name, points, weights, note):
    ac = gudhi.AlphaComplex(points=points, weights=weights, precision="exact")
    st = ac.create_simplex_tree()
    st.compute_persistence(homology_coeff_field=2, persistence_dim_max=True)
    simplices = [[sorted(s), f] for s, f in st.get_filtration()]
    pairs = [[dim, b, None if d == float("inf") else d] for dim, (b, d) in st.persistence()]
    return {"name": name, "note": note, "points": [list(map(float, p)) for p in points],
            "weights": [float(w) for w in weights], "simplices": simplices, "pairs": pairs}


def main():
    cases = []
    rng = np.random.default_rng(20261015)
    # research report 01 §1.3.1: 30 points, a copy of point 0 with weight 0.01
    pts = rng.random((30, 3)).tolist()
    cases.append(case("30 points + a heavier copy of point 0", pts + [pts[0]], [0.0] * 30 + [0.01],
                      "the case of research report 01, 1.3.1, on other random points"))
    # heavier copies, then lighter copies, of every fifth point
    pts = rng.random((60, 3)).tolist()
    copies = [pts[i] for i in range(0, 60, 5)]
    cases.append(case("60 points + 12 heavier copies", pts + copies, [0.0] * 60 + [0.01] * 12,
                      "the copies are the vertices; points 0, 5, ..., 55 are hidden"))
    w = (0.01 + 0.01 * rng.random(60)).tolist()
    cases.append(case("60 points + 12 lighter copies", pts + copies, w + [0.0] * 12,
                      "the originals are the vertices; the copies are hidden"))
    # weighted cloud, copies heavier and lighter by 0.005, hull vertices among them
    pts = rng.random((40, 3)).tolist()
    w = (0.02 * rng.random(40)).tolist()
    extra_p, extra_w = [], []
    for k, i in enumerate(range(0, 40, 4)):
        extra_p.append(pts[i])
        extra_w.append(w[i] + 0.005 if k % 2 == 0 else max(w[i] - 0.005, 0.0) if w[i] > 0.005 else w[i] + 0.004)
    cases.append(case("40 weighted points + 10 copies, heavier and lighter", pts + extra_p, w + extra_w,
                      "each position keeps its heaviest copy"))
    # five copies of one interior position, the heaviest neither first nor last
    pts = rng.random((25, 3)).tolist()
    p = [0.5, 0.5, 0.5]
    cases.append(case("25 points + 5 copies of one position", pts + [p] * 5,
                      [0.0] * 25 + [0.002, 0.004, 0.009, 0.006, 0.001],
                      "index 27, weight 0.009, is the vertex"))
    # coplanar (the planar path, rank 2): heavier and lighter copies
    uv = rng.random((40, 2))
    pts = [[float(u), float(v), 0.0] for u, v in uv]  # exactly coplanar
    w = (0.01 * rng.random(40)).tolist()
    extra_p, extra_w = [], []
    for k, i in enumerate(range(0, 40, 5)):
        extra_p.append(pts[i])
        extra_w.append(w[i] + 0.005 if k % 2 == 0 else w[i] + 0.002 if w[i] < 0.004 else w[i] - 0.004)
    cases.append(case("40 coplanar points + 8 copies, heavier and lighter", pts + extra_p, w + extra_w,
                      "the planar path: each position keeps its heaviest copy"))
    data = {"generator": "scripts/generate_repeated_positions_oracle.py", "gudhi": gudhi.__version__,
            "numpy": np.__version__, "cases": cases}
    OUT.parent.mkdir(parents=True, exist_ok=True)
    # One line per case field: the file stays small and diffs stay readable.
    text = json.dumps({k: v for k, v in data.items() if k != "cases"}, indent=1)[:-2]
    text += ',\n "cases": [\n' + ",\n".join("  " + json.dumps(c, separators=(",", ":")) for c in cases) + "\n ]\n}\n"
    OUT.write_text(text)
    print(f"{len(cases)} cases written to {OUT}")


if __name__ == "__main__":
    main()
