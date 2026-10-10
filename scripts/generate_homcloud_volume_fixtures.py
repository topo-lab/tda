#!/usr/bin/env python3
"""Generate committed HomCloud JSON fixtures for volume-optimal cycle comparison.

HomCloud is GPL-3.0-or-later. This script calls HomCloud as an *external* oracle
and writes JSON snapshots only. It does not copy, vendor, or translate HomCloud
source into the MIT package.

Usage:
  /Users/hina/anaconda3/envs/TDA/bin/python scripts/generate_homcloud_volume_fixtures.py
  # or: python scripts/generate_homcloud_volume_fixtures.py  (if homcloud is installed)

If HomCloud is missing, exit non-zero with a clear message (CI can skip live
regeneration; committed fixtures still drive the always-on WASM compare).
"""
from __future__ import annotations

import json
import argparse
import math
import sys
from pathlib import Path

OUT_DIR = Path(__file__).resolve().parents[1] / "test" / "fixtures" / "homcloud_volume_optimal"


def _homcloud_version() -> str:
    try:
        from importlib.metadata import version

        return version("homcloud")
    except Exception:
        import homcloud

        return str(getattr(homcloud, "__version__", "unknown"))


def _boundary_vertex_indexes(ov) -> list[int]:
    """Best-effort vertex indexes from HomCloud OptimalVolume / PHTrees node."""
    # HomCloud 4.x: boundary_points() returns symbol strings without by=.
    # Newer docs mention by="vindexes" / by="vertex_indexes".
    pts = None
    for kwargs in (
        {"by": "vindexes"},
        {"by": "vertex_indexes"},
        {},
    ):
        try:
            if kwargs:
                pts = ov.boundary_points(**kwargs)
            else:
                pts = ov.boundary_points()
            break
        except TypeError:
            continue
    if pts is None:
        try:
            pts = ov.boundary_points_symbols()
        except Exception as exc:  # pragma: no cover
            raise RuntimeError(f"cannot read boundary points: {exc}") from exc

    out: list[int] = []
    for p in pts:
        if isinstance(p, (list, tuple)):
            # coordinate form — not expected for abstract filtrations
            raise RuntimeError(
                "got coordinates from boundary_points; use symbols/vindexes"
            )
        out.append(int(p))
    return sorted(set(out))


def _pairs_from_diagram(pd, degree: int) -> list[dict]:
    import numpy as np

    pairs_out = []
    for pair in pd.pairs():
        birth = float(pair.birth)
        death = float(pair.death)
        if not math.isfinite(death):
            continue
        ov = pair.optimal_volume()
        pairs_out.append(
            {
                "birth": birth,
                "death": death,
                "degree": degree,
                "boundary_vertex_indexes": _boundary_vertex_indexes(ov),
            }
        )
    pairs_out.sort(key=lambda p: (p["birth"], p["death"], p["boundary_vertex_indexes"]))
    return pairs_out


def fixture_triangle(hc) -> dict:
    simp = {
        (0,): 0.0,
        (1,): 0.0,
        (2,): 0.0,
        (0, 1): 1.0,
        (1, 2): 1.0,
        (0, 2): 2.0,
        (0, 1, 2): 3.0,
    }
    pdlist = hc.PDList.from_simplicial_levelset(simp, save_boundary_map=True)
    pd1 = pdlist.dth_diagram(1)
    return {
        "source": "homcloud",
        "version": _homcloud_version(),
        "case": "triangle_cavity_r2",
        "ambient_dim": 2,
        "homology_degree": 1,
        "method_note": "from_simplicial_levelset + Pair.optimal_volume()",
        "filtration": {
            "simplices": [
                {"vertices": [0], "filtration": 0.0},
                {"vertices": [1], "filtration": 0.0},
                {"vertices": [2], "filtration": 0.0},
                {"vertices": [0, 1], "filtration": 1.0},
                {"vertices": [1, 2], "filtration": 1.0},
                {"vertices": [0, 2], "filtration": 2.0},
                {"vertices": [0, 1, 2], "filtration": 3.0},
            ]
        },
        "pairs": _pairs_from_diagram(pd1, degree=1),
    }


def fixture_tetra(hc) -> dict:
    simp = {
        (0,): 0.0,
        (1,): 0.0,
        (2,): 0.0,
        (3,): 0.0,
        (0, 1): 1.0,
        (0, 2): 1.0,
        (0, 3): 1.0,
        (1, 2): 1.0,
        (1, 3): 1.0,
        (2, 3): 1.0,
        (0, 1, 2): 2.0,
        (0, 1, 3): 2.0,
        (0, 2, 3): 2.0,
        (1, 2, 3): 3.0,
        (0, 1, 2, 3): 4.0,
    }
    pdlist = hc.PDList.from_simplicial_levelset(simp, save_boundary_map=True)
    pd2 = pdlist.dth_diagram(2)
    return {
        "source": "homcloud",
        "version": _homcloud_version(),
        "case": "tetrahedron_cavity_r3",
        "ambient_dim": 3,
        "homology_degree": 2,
        "method_note": "from_simplicial_levelset + Pair.optimal_volume()",
        "filtration": {
            "simplices": [
                {"vertices": [0], "filtration": 0.0},
                {"vertices": [1], "filtration": 0.0},
                {"vertices": [2], "filtration": 0.0},
                {"vertices": [3], "filtration": 0.0},
                {"vertices": [0, 1], "filtration": 1.0},
                {"vertices": [0, 2], "filtration": 1.0},
                {"vertices": [0, 3], "filtration": 1.0},
                {"vertices": [1, 2], "filtration": 1.0},
                {"vertices": [1, 3], "filtration": 1.0},
                {"vertices": [2, 3], "filtration": 1.0},
                {"vertices": [0, 1, 2], "filtration": 2.0},
                {"vertices": [0, 1, 3], "filtration": 2.0},
                {"vertices": [0, 2, 3], "filtration": 2.0},
                {"vertices": [1, 2, 3], "filtration": 3.0},
                {"vertices": [0, 1, 2, 3], "filtration": 4.0},
            ]
        },
        "pairs": _pairs_from_diagram(pd2, degree=2),
    }


def fixture_square(hc) -> dict:
    simp = {
        (0,): 0.0,
        (1,): 0.0,
        (2,): 0.0,
        (3,): 0.0,
        (0, 1): 1.0,
        (1, 2): 1.0,
        (2, 3): 1.0,
        (3, 0): 1.0,
        (0, 2): 1.5,
        (0, 1, 2): 2.0,
        (0, 2, 3): 3.0,
    }
    pdlist = hc.PDList.from_simplicial_levelset(simp, save_boundary_map=True)
    pd1 = pdlist.dth_diagram(1)
    return {
        "source": "homcloud",
        "version": _homcloud_version(),
        "case": "square_two_triangles_r2",
        "ambient_dim": 2,
        "homology_degree": 1,
        "method_note": "from_simplicial_levelset + Pair.optimal_volume()",
        "filtration": {
            "simplices": [
                {"vertices": [0], "filtration": 0.0},
                {"vertices": [1], "filtration": 0.0},
                {"vertices": [2], "filtration": 0.0},
                {"vertices": [3], "filtration": 0.0},
                {"vertices": [0, 1], "filtration": 1.0},
                {"vertices": [1, 2], "filtration": 1.0},
                {"vertices": [2, 3], "filtration": 1.0},
                {"vertices": [3, 0], "filtration": 1.0},
                {"vertices": [0, 2], "filtration": 1.5},
                {"vertices": [0, 1, 2], "filtration": 2.0},
                {"vertices": [0, 2, 3], "filtration": 3.0},
            ]
        },
        "pairs": _pairs_from_diagram(pd1, degree=1),
    }


def fixture_alpha_tetrahedron_phtrees(hc) -> dict:
    """HomCloud PHTrees on example_data('tetrahedron'); squared filtration.

    Caveat: HomCloud alpha birth/death are squared radii by default (squared=True).
    Our WASM alpha complex also uses squared radii, but Delaunay/alpha
    implementations may differ numerically — compare boundary vertex sets, not
    bit-identical times, when cross-checking live.
    """
    import numpy as np

    pc = hc.example_data("tetrahedron")
    pdlist = hc.PDList.from_alpha_filtration(
        pc, save_boundary_map=True, save_phtrees=True, squared=True
    )
    pd = pdlist.dth_diagram(2)
    trees = pd.load_phtrees()
    pairs_out = []
    for birth, death in zip(pd.births.tolist(), pd.deaths.tolist()):
        if not math.isfinite(death):
            continue
        node = trees.pair_node_nearest_to(float(birth), float(death))
        syms = node.boundary_points_symbols()
        pairs_out.append(
            {
                "birth": float(node.birth_time()),
                "death": float(node.death_time()),
                "degree": 2,
                "boundary_vertex_indexes": sorted({int(s) for s in syms}),
            }
        )
    pairs_out.sort(key=lambda p: (p["birth"], p["death"]))
    return {
        "source": "homcloud",
        "version": _homcloud_version(),
        "case": "alpha_tetrahedron_phtrees",
        "ambient_dim": 3,
        "homology_degree": 2,
        "method_note": (
            "from_alpha_filtration(save_phtrees=True) + pair_node_nearest_to; "
            "squared filtration (HomCloud default). Boundary from "
            "boundary_points_symbols."
        ),
        "squared_filtration_caveat": True,
        "point_cloud": np.asarray(pc, dtype=float).tolist(),
        "pairs": pairs_out,
    }


def main() -> int:
    global OUT_DIR
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--out-dir', type=Path, default=OUT_DIR)
    OUT_DIR = parser.parse_args().out_dir
    try:
        import homcloud.interface as hc
    except ImportError as exc:
        print(
            "HomCloud is not installed. Install externally (GPL-3.0-or-later), e.g.\n"
            "  pip install homcloud\n"
            "or use /Users/hina/anaconda3/envs/TDA/bin/python.\n"
            "Committed fixtures under test/fixtures/homcloud_volume_optimal/ remain valid.",
            file=sys.stderr,
        )
        print(f"ImportError: {exc}", file=sys.stderr)
        return 1

    OUT_DIR.mkdir(parents=True, exist_ok=True)
    fixtures = [
        ("triangle_cavity_r2.json", fixture_triangle(hc)),
        ("tetrahedron_cavity_r3.json", fixture_tetra(hc)),
        ("square_two_triangles_r2.json", fixture_square(hc)),
        ("alpha_tetrahedron_phtrees.json", fixture_alpha_tetrahedron_phtrees(hc)),
    ]
    for name, data in fixtures:
        path = OUT_DIR / name
        path.write_text(json.dumps(data, indent=2, sort_keys=False) + "\n")
        print(f"wrote {path} ({len(data.get('pairs', []))} pairs)")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
