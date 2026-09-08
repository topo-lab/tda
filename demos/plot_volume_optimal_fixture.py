#!/usr/bin/env python3
"""Optional matplotlib helper for volume-optimal cycle fixtures (offline).

Does not import HomCloud. Reads committed JSON fixtures and draws a simple
2D sketch of cycle vertices for triangle/square presets. For tetrahedron,
draws a projected wireframe.

Usage:
  python3 demos/plot_volume_optimal_fixture.py test/fixtures/homcloud_volume_optimal/triangle_cavity_r2.json
"""
from __future__ import annotations

import json
import sys
from pathlib import Path


def main() -> int:
    if len(sys.argv) < 2:
        print(__doc__)
        return 2
    path = Path(sys.argv[1])
    data = json.loads(path.read_text())
    try:
        import matplotlib.pyplot as plt
    except ImportError:
        print("matplotlib not installed; skipping plot", file=sys.stderr)
        return 1

    case = data.get("case", path.stem)
    pairs = data.get("pairs", [])
    fig, ax = plt.subplots(figsize=(5, 5))
    ax.set_title(f"{case}\n(source={data.get('source')}, v={data.get('version')})")

    # Layout presets for known abstract filtrations
    layouts = {
        "triangle_cavity_r2": {0: (0, 0), 1: (1, 0), 2: (0.5, 0.87)},
        "square_two_triangles_r2": {0: (0, 0), 1: (1, 0), 2: (1, 1), 3: (0, 1)},
        "tetrahedron_cavity_r3": {
            0: (0.0, 0.0),
            1: (1.0, 0.0),
            2: (0.5, 0.87),
            3: (0.5, 0.35),
        },
        "alpha_tetrahedron_phtrees": {
            0: (0.0, 0.0),
            1: (1.0, 0.0),
            2: (0.5, 0.87),
            3: (0.5, 0.35),
        },
    }
    pos = layouts.get(case)
    if not pos and data.get("point_cloud"):
        pos = {}
        for i, p in enumerate(data["point_cloud"]):
            if len(p) >= 2:
                pos[i] = (float(p[0]) * 0.1, float(p[1]) * 0.1)
    if not pos:
        print("no layout for case", case, file=sys.stderr)
        return 1

    for i, (x, y) in pos.items():
        ax.plot([x], [y], "o", color="#64748b")
        ax.text(x + 0.03, y + 0.03, str(i))

    colors = ["#f97316", "#22d3ee", "#a78bfa", "#34d399"]
    for idx, pair in enumerate(pairs):
        verts = pair.get("boundary_vertex_indexes", [])
        xs = [pos[v][0] for v in verts if v in pos]
        ys = [pos[v][1] for v in verts if v in pos]
        if len(xs) >= 2:
            # close polygon
            xs = xs + [xs[0]]
            ys = ys + [ys[0]]
            ax.plot(
                xs,
                ys,
                "-",
                color=colors[idx % len(colors)],
                linewidth=2,
                label=f"({pair['birth']}, {pair['death']})",
            )
    ax.set_aspect("equal")
    ax.legend(fontsize=8)
    ax.grid(True, alpha=0.3)
    out = path.with_suffix(".png")
    fig.tight_layout()
    fig.savefig(out, dpi=140)
    print("wrote", out)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
