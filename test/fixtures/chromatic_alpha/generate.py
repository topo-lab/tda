"""Generate portable numerical expectations from independent geometry and topology oracles.

Run in Fable's numpy/scipy environment. Supply its oracle directory and a
Python executable with GUDHI. Neither oracle is a package dependency.
"""

import argparse
from itertools import combinations, combinations_with_replacement
import json
from pathlib import Path
import subprocess
import sys

import numpy as np


def clouds(seed):
    for d in (2, 3):
        for c in range(1, 7 - d):
            for i in range(3):
                case_seed = seed + 100 * d + 10 * c + i
                rng = np.random.default_rng(case_seed)
                n = 7 + i
                p = rng.integers(-512, 513, (n, d)) / 256
                labels = rng.permutation(np.arange(n) % c)
                yield f"seed-{case_seed}-d{d}-c{c}", p, labels, "generic"
    for name, p, c, _ in flat_clouds():
        yield name, p, c, "flat"
    for name, p, c in degenerate_clouds():
        if name.startswith(
            ("grid 4x4", "cocircular 12 + 2, 2", "square with", "shared bisector")
        ):
            yield name, p, c, "tie"
    yield (
        "ring_and_centre",
        [[1, 0], [0, 1], [-1, 0], [0, -1], [0, 0]],
        [0, 0, 0, 0, 1],
        "tie",
    )
    yield (
        "four singleton colours in the plane",
        [[0, 0], [1, 0], [0, 1], [1, 1]],
        [0, 1, 2, 3],
        "generic",
    )
    tiny = (
        np.array([[1, 0], [0, 2], [1, 3], [-2, 1], [3, 1], [4, -2]], float) * 2.0**-500
    )
    # Independent low bits on the x and y axes exceed the fast 3D
    # predicate's exponent range when the colour coordinate is exactly one.
    tiny[0, 0] = np.nextafter(tiny[0, 0], np.inf)
    tiny[1, 1] = np.nextafter(tiny[1, 1], np.inf)
    yield "tiny two-colour lift", tiny, [0, 1, 0, 1, 1, 0], "wide"
    yield (
        "mixed exponents",
        [[0, 0], [2**-64, 0], [1, 1], [-2, 3], [2**64, -1]],
        [0, 1, 0, 1, 1],
        "wide",
    )
    yield (
        "copies and signed zero",
        [[0, 0], [0, -0.0], [0, 0], [0, 2], [1, 0], [0, 0], [2, 1]],
        [0, 0, 1, 0, 1, 0, 0],
        "copies",
    )
    yield (
        "survivors and all points on a triangle",
        [[0, 0], [1, 0], [0, 0], [0, 2], [1, 0]],
        [0, 0, 1, 1, 1],
        "tie",
    )


def make_case(name, points, labels, kind):
    cloud = co.Cloud(points, labels)
    representatives, ids, copies = {}, [], []
    for i, (p, c) in enumerate(zip(cloud.points, cloud.colors)):
        key = (*p, c)
        if key in representatives:
            copies.append((representatives[key], i))
        else:
            representatives[key] = i
            ids.append(i)
    reduced = co.Cloud(cloud.points[ids], cloud.colors[ids])
    nerve = co.build_definition(reduced, search="exact").values
    faces = nerve
    if kind in ("tie", "copies"):
        priority = sorted(
            range(len(ids)),
            key=lambda i: (*reduced.points[i], reduced.colors[i]),
            reverse=True,
        )
        faces = co.sos_triangulation(reduced, priority)
        assert faces and faces <= nerve.keys()
    values = {tuple(ids[v] for v in s): nerve[s] for s in faces}
    for rep, copy in copies:
        values[(copy,)] = values[(rep, copy)] = 0.0

    colors = sorted(set(map(int, cloud.colors)))
    selections = [
        list(t) for k in range(1, len(colors) + 1) for t in combinations(colors, k)
    ]
    cech = hc.cech_filtration(cloud.points, 3) if kind != "wide" else None
    probes = []
    if cech is not None:
        for selected in selections:
            subset = {
                s: r
                for s, r in cech.items()
                if all(cloud.colors[v] in selected for v in s)
            }
            # Gaps between distinct positive critical values avoid thresholds
            # that split a mathematical tie as a result of rounding.
            crit = sorted(set(subset.values()) | set(cech.values()))
            gaps = [
                (a + b) / 2
                for a, b in zip(crit, crit[1:])
                if b - a > 1e-7 * max(1.0, b)
            ]
            radii = sorted(
                set(
                    [
                        0.0,
                        *(gaps[int(q * (len(gaps) - 1))] for q in (0.25, 0.6) if gaps),
                        1.1 * crit[-1],
                    ]
                )
            )
            for r, R in combinations_with_replacement(radii, 2):
                small = {s for s, v in subset.items() if v <= r}
                large = {s for s, v in cech.items() if v <= R}
                probes.append(
                    [
                        selected,
                        r,
                        R,
                        hc.map_ranks(small, large, 2),
                        hc.map_ranks(small, small, 2),
                    ]
                )
    return dict(
        name=name,
        kind=kind,
        points=cloud.points.tolist(),
        colors=cloud.colors.tolist(),
        simplices=[[list(s), v] for s, v in sorted(values.items())],
        probes=probes,
    )


def check_gudhi(cases):
    import gudhi

    total = 0
    for case in cases:
        if case["kind"] != "generic":
            continue
        for color in set(case["colors"]):
            ids = [i for i, c in enumerate(case["colors"]) if c == color]
            expected = {
                tuple(s): v for s, v in case["simplices"] if all(i in ids for i in s)
            }
            points = [case["points"][i] for i in ids]
            tree = gudhi.AlphaComplex(
                points=points, precision="exact"
            ).create_simplex_tree()
            got = {tuple(ids[i] for i in s): v for s, v in tree.get_filtration()}
            assert got.keys() == expected.keys()
            assert all(np.isclose(got[s], expected[s], rtol=2**-44, atol=0) for s in got)
            total += len(got)
    print(f"GUDHI {gudhi.__version__}: {total} exact single-colour simplex comparisons")


if __name__ == "__main__":
    if sys.argv[1:] == ["--check-gudhi"]:
        check_gudhi(json.load(sys.stdin))
        sys.exit()
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("oracle", type=Path)
    parser.add_argument("gudhi_python")
    parser.add_argument("--seed", type=int, default=24000)
    parser.add_argument(
        "--output", type=Path, default=Path(__file__).with_name("cases.json")
    )
    args = parser.parse_args()
    sys.path.insert(0, str(args.oracle.resolve()))
    import chromatic_oracle as co
    import homology_check as hc
    from flat_input_check import clouds as flat_clouds
    from degenerate_check import clouds as degenerate_clouds

    cases = []
    for case in clouds(args.seed):
        out = make_case(*case)
        print(out["name"], len(out["simplices"]), len(out["probes"]), flush=True)
        cases.append(out)
    data = json.dumps(cases, allow_nan=False, separators=(",", ":"))
    subprocess.run(
        [args.gudhi_python, __file__, "--check-gudhi"],
        input=data,
        text=True,
        check=True,
    )
    args.output.write_text(
        "[\n"
        + ",\n".join(
            json.dumps(c, separators=(",", ":"), allow_nan=False) for c in cases
        )
        + "\n]\n"
    )
