"""Chromatic alpha, coupled alpha, and inclusions. All radii below are squared."""

import json
from pathlib import Path

import topolab_tda as tda


def image_ranks(k, row, r, upper):
    """Image ranks over F2 from the selected row at r to the whole at upper."""
    inside = set(row)
    steps = [
        (s.vertices, 0 if i in inside and s.filtration <= r else 1)
        for i, s in enumerate(tda.materialize(k))
        if s.filtration <= upper
    ]
    bars = tda.persistence(tda.flatten(steps)).pairs
    return [
        sum(int(b == 0 and d == float("inf")) for b, d in bars[j])
        if j < len(bars)
        else 0
        for j in (0, 1)
    ]


def examples():
    data = json.loads(
        (
            Path(__file__).resolve().parents[2] / "examples/chromatic-alpha/points.json"
        ).read_text()
    )
    p = data["circles"]
    colors = [i % 2 for i in range(len(p))]
    k = tda.chromatic_alpha_complex(p, colors=colors)
    mono = tda.chromatic_alpha_complex(p, colors=[0] * len(p))
    red, blue = (tda.chromatic_subcomplex_indices(k, colors, [c]) for c in (0, 1))
    circles = dict(
        monochromatic=len(mono.filtrations),
        chromatic=len(k.filtrations),
        red=len(red),
        blue=len(blue),
        ranks=[
            image_ranks(k, red, r, upper)
            for r, upper in [(0, 0), (0.2, 0.5), (0.2, 1.5)]
        ],
    )

    # A is the inner circle. S consists of every second site of A.
    circle = p[::2]
    colors = [i % 2 for i in range(len(circle))]
    coupled = {}
    for mode in ["subset-x-and-complement", "subset-x-and-all-points"]:
        upper = tda.coupled_alpha_complex(circle, colors=colors, encoding=mode)
        labels = (
            colors if mode == "subset-x-and-complement" else [0] * colors.count(0) + [1] * len(circle)
        )
        row = tda.chromatic_subcomplex_indices(upper, labels, [0])
        coupled[mode] = dict(
            simplices=len(upper.filtrations),
            source=len(row),
            ranks=image_ranks(upper, row, 0.6, 0.7),
        )

    nested = tda.chromatic_alpha_complex(
        data["sphere"], colors=[0, 0, 1, 1, 2, 2], layers=3
    )
    rows = [row[nested.complex.filtrations[row] <= 0.5].tolist() for row in nested.rows]

    colors = [0, 0, 1, 2]
    tetra = tda.chromatic_alpha_complex(data["tetrahedron"], colors=colors)
    cells = tda.materialize(tetra)
    h2 = []
    for subset in ([0, 1], [0, 2], [1, 2], [0, 1, 2]):
        row = tda.chromatic_subcomplex_indices(tetra, colors, subset)
        bars = tda.persistence(tda.flatten([cells[i] for i in row]))
        h2.append(
            [
                int(b[2]) if len(b) > 2 else 0
                for b in (tda.betti_numbers(bars, r) for r in (2.8, 3.0))
            ]
        )
    return dict(circles=circles, coupled=coupled, rows=rows, h2=h2)


if __name__ == "__main__":
    print(json.dumps(examples()))
