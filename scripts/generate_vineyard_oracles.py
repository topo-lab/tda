#!/usr/bin/env python3
"""GUDHI 3.12 reference diagrams for vineyard, cubicalVineyard and ripsVineyard.

    python scripts/generate_vineyard_oracles.py [--output path/to/gudhi_oracle.json]

Never runs our implementation. Writes test/fixtures/vineyard_gudhi/gudhi_oracle.json
by default (the Node test reads that file and needs no Python). Needs gudhi 3.12
and numpy (scripts/requirements-oracles.txt).

For each of 30 seeded inputs (10 simplicial, 10 cubical, 10 Rips), records
GUDHI's persistence pairs over Z/2 and Z/3 at every integer frame and at
interpolated times t = m + 0.25, m + 0.5, m + 0.75 between consecutive frames,
using per-simplex / per-cell linear interpolation as the vineyard defines it:

- Simplicial: gudhi.SimplexTree with the frame values and linearly interpolated
  per-simplex values (including ties, interleaved dimensions, RP^2 2-torsion
  and M(Z/3, 1) 3-torsion).
- Cubical: gudhi.CubicalComplex with top_dimensional_cells (T-construction) at
  frames; between frames, per-cell linear interpolation of all_cells() written
  into a fresh CubicalComplex before compute_persistence.
- Rips: gudhi.RipsComplex on each cloud at frames (full skeleton when
  maxEdgeLength is infinite, or the shared union-of-edges flag complex when
  finite), and gudhi.SimplexTree with linearly interpolated per-simplex Rips
  values between frames, keeping homology dimensions 0..maxDim.
"""
import argparse
import itertools
import json
import math
import sys
from pathlib import Path

import gudhi
import numpy as np

DEFAULT_OUT = (
    Path(__file__).resolve().parent.parent
    / "test"
    / "fixtures"
    / "vineyard_gudhi"
    / "gudhi_oracle.json"
)
SEED = 20261127
FIELDS = (2, 3)
INTERP_STEPS = (0.25, 0.5, 0.75)


def sample_times(num_frames):
    times = []
    for m in range(num_frames):
        times.append(float(m))
        if m + 1 < num_frames:
            for s in INTERP_STEPS:
                times.append(float(m) + s)
    return times


def simplex_tree_pairs(simplices, values, field, max_dim=None):
    st = gudhi.SimplexTree()
    # Insert in increasing dimension order so face filtrations are already set
    # and never overwritten.
    order = sorted(range(len(simplices)), key=lambda i: (len(simplices[i]), simplices[i]))
    for i in order:
        st.insert(simplices[i], filtration=float(values[i]))
    assert not st.make_filtration_non_decreasing(), "non-monotone simplicial filtration"
    st.compute_persistence(homology_coeff_field=field, persistence_dim_max=True)
    top = st.dimension() if max_dim is None else min(st.dimension(), max_dim)
    pairs = []
    for dim in range(top + 1):
        for birth, death in st.persistence_intervals_in_dimension(dim):
            b = float(birth)
            e = None if math.isinf(death) else float(death)
            if e is None or e > b:
                pairs.append([dim, b, e])
    pairs.sort(key=lambda p: (p[0], p[1], math.inf if p[2] is None else p[2]))
    return pairs


def cubical_pairs_from_top(gudhi_dims, flat_top, field):
    cub = gudhi.CubicalComplex(dimensions=gudhi_dims, top_dimensional_cells=flat_top)
    cub.compute_persistence(homology_coeff_field=field)
    pairs = []
    for dim in range(cub.dimension() + 1):
        for birth, death in cub.persistence_intervals_in_dimension(dim):
            b = float(birth)
            e = None if math.isinf(death) else float(death)
            if e is None or e > b:
                pairs.append([dim, b, e])
    pairs.sort(key=lambda p: (p[0], p[1], math.inf if p[2] is None else p[2]))
    return pairs, cub.all_cells().copy()


def cubical_pairs_from_all_cells(gudhi_dims, all_cells, field):
    cub = gudhi.CubicalComplex(
        dimensions=gudhi_dims,
        top_dimensional_cells=np.zeros(math.prod(gudhi_dims), dtype=np.float64),
    )
    cub.all_cells()[:] = all_cells
    cub.compute_persistence(homology_coeff_field=field)
    pairs = []
    for dim in range(cub.dimension() + 1):
        for birth, death in cub.persistence_intervals_in_dimension(dim):
            b = float(birth)
            e = None if math.isinf(death) else float(death)
            if e is None or e > b:
                pairs.append([dim, b, e])
    pairs.sort(key=lambda p: (p[0], p[1], math.inf if p[2] is None else p[2]))
    return pairs


def euclidean(a, b):
    """Exact IEEE 754 Euclidean distance without FMA, matching WASM f64."""
    s = 0.0
    for x, y in zip(a, b):
        diff = float(x) - float(y)
        s += diff * diff
    return math.sqrt(s)


def distance_matrix(pts):
    n = len(pts)
    dm = np.zeros((n, n), dtype=np.float64)
    for i in range(n):
        for j in range(i + 1, n):
            d = euclidean(pts[i], pts[j])
            dm[i, j] = d
            dm[j, i] = d
    return dm


def full_skeleton(n, max_simplex_dim):
    return [
        list(s)
        for size in range(1, max_simplex_dim + 2)
        for s in itertools.combinations(range(n), size)
    ]


def close_triangles(triangles):
    seen = set()
    for t in triangles:
        for size in range(1, len(t) + 1):
            for face in itertools.combinations(sorted(t), size):
                seen.add(face)
    return [list(s) for s in sorted(seen, key=lambda s: (len(s), s))]


def rp2_simplices():
    triangles = [
        [0, 1, 2], [0, 1, 3], [0, 2, 4], [0, 3, 5], [0, 4, 5],
        [1, 2, 5], [1, 3, 4], [1, 4, 5], [2, 3, 4], [2, 3, 5],
    ]
    return close_triangles(triangles)


def moore_z3_simplices():
    # 13-vertex, 79-simplex triangulation of the Moore space M(Z/3, 1):
    # H_*(M; Z/2) = (Z/2, 0, 0), H_*(M; Z/3) = (Z/3, Z/3, Z/3).
    outer = [0, 1, 2, 0, 1, 2, 0, 1, 2]
    middle = list(range(3, 12))
    triangles = []
    for i in range(9):
        ni = (i + 1) % 9
        triangles.append([outer[i], outer[ni], middle[i]])
        triangles.append([outer[ni], middle[i], middle[ni]])
        triangles.append([middle[i], middle[ni], 12])
    return close_triangles(triangles)


def random_monotone_frame(rng, simplices, *, lo=0.0, hi=10.0, step_hi=2.0, quantize=None, lower_star=False):
    index = {tuple(s): i for i, s in enumerate(simplices)}
    vals = [0.0] * len(simplices)
    if lower_star:
        n_verts = sum(1 for s in simplices if len(s) == 1)
        g = [float(rng.integers(int(lo), int(hi) + 1)) for _ in range(n_verts)]
        for i, s in enumerate(simplices):
            vals[i] = max(g[v] for v in s)
        return vals
    for i, s in enumerate(simplices):
        if len(s) == 1:
            v = float(rng.uniform(lo, hi))
        else:
            face_max = max(vals[index[tuple(s[:j] + s[j + 1:])]] for j in range(len(s)))
            v = face_max + float(rng.uniform(0.0, step_hi))
        if quantize is not None:
            v = round(v / quantize) * quantize
            if len(s) > 1:
                face_max = max(vals[index[tuple(s[:j] + s[j + 1:])]] for j in range(len(s)))
                v = max(v, face_max)
        vals[i] = v
    return vals


def has_interleaved_dims(simplices, frame):
    by_dim = {}
    for s, v in zip(simplices, frame):
        by_dim.setdefault(len(s) - 1, []).append(v)
    return 0 in by_dim and 1 in by_dim and min(by_dim[1]) < max(by_dim[0])


def build_simplicial_cases(rng):
    specs = [
        ("simplicial_2d_interleaved_1", full_skeleton(7, 2), 3, dict(lo=0.0, hi=8.0, step_hi=1.5)),
        ("simplicial_2d_interleaved_2", full_skeleton(8, 2), 4, dict(lo=0.0, hi=10.0, step_hi=1.5)),
        ("simplicial_3d_interleaved", full_skeleton(6, 3), 3, dict(lo=0.0, hi=9.0, step_hi=1.5)),
        ("simplicial_ties_lower_star", full_skeleton(7, 2), 3, dict(lo=0, hi=3, lower_star=True)),
        ("simplicial_ties_interleaved", full_skeleton(6, 2), 4, dict(lo=0.0, hi=4.0, step_hi=1.5, quantize=0.5)),
        ("simplicial_rp2_smooth", rp2_simplices(), 3, dict(lo=0.0, hi=8.0, step_hi=1.5)),
        ("simplicial_rp2_ties", rp2_simplices(), 3, dict(lo=0.0, hi=4.0, step_hi=2.0, quantize=1.0)),
        ("simplicial_moore_z3", moore_z3_simplices(), 3, dict(lo=0.0, hi=8.0, step_hi=1.5)),
        ("simplicial_signed_wide", full_skeleton(7, 2), 3, dict(lo=-50.0, hi=50.0, step_hi=12.0)),
        ("simplicial_single_frame", full_skeleton(7, 2), 1, dict(lo=0.0, hi=5.0, step_hi=1.5, quantize=0.5)),
    ]
    cases = []
    for name, simplices, n_frames, kwargs in specs:
        frames = [random_monotone_frame(rng, simplices, **kwargs) for _ in range(n_frames)]
        if not kwargs.get("lower_star", False):
            assert any(has_interleaved_dims(simplices, f) for f in frames), f"{name}: dims did not interleave"
        times = sample_times(n_frames)
        diagrams = []
        for t in times:
            if t.is_integer():
                vals = frames[int(t)]
            else:
                m = int(math.floor(t))
                s = t - m
                vals = [(1.0 - s) * a + s * b for a, b in zip(frames[m], frames[m + 1])]
            diagrams.append({
                str(p): simplex_tree_pairs(simplices, vals, p)
                for p in FIELDS
            })
        if "rp2" in name or "moore_z3" in name:
            assert any(d["2"] != d["3"] for d in diagrams), f"{name}: expected Z/2 != Z/3"
        cases.append({
            "name": name,
            "simplices": simplices,
            "frames": frames,
            "times": times,
            "diagrams": diagrams,
        })
    return cases


def build_cubical_cases(rng):
    def make_ring_frames():
        # 5x5 grid with ring/peaks/valleys swapping heights for rich H0 and H1 switches
        f0 = np.array([
            [0.0, 0.2, 0.1, 0.3, 0.0],
            [0.1, 4.0, 4.5, 4.2, 0.2],
            [0.2, 4.3, 0.4, 4.1, 0.1],
            [0.0, 4.1, 4.4, 4.0, 0.3],
            [0.1, 0.2, 0.0, 0.1, 0.2],
        ], dtype=np.float64)
        f1 = np.array([
            [3.5, 3.2, 0.2, 3.1, 3.4],
            [3.1, 0.3, 0.1, 0.4, 3.2],
            [0.1, 0.2, 5.0, 0.3, 0.2],
            [3.3, 0.4, 0.2, 0.1, 3.0],
            [3.4, 3.1, 0.3, 3.2, 3.5],
        ], dtype=np.float64)
        f2 = np.array([
            [0.5, 2.0, 0.4, 2.1, 0.6],
            [2.2, 0.1, 3.8, 0.2, 2.0],
            [0.3, 3.9, 0.0, 3.7, 0.4],
            [2.1, 0.2, 3.6, 0.1, 2.3],
            [0.4, 2.2, 0.5, 2.0, 0.3],
        ], dtype=np.float64)
        return [f0.ravel().tolist(), f1.ravel().tolist(), f2.ravel().tolist()]

    def make_3d_cavity_frames():
        # 3x3x3 grid: low outer shell + high center -> swapped -> perturbed
        f0 = np.full((3, 3, 3), 0.5, dtype=np.float64)
        f0[1, 1, 1] = 8.0
        f0 += rng.uniform(0.0, 0.4, size=(3, 3, 3))
        f1 = np.full((3, 3, 3), 6.0, dtype=np.float64)
        f1[1, 1, 1] = 0.2
        f1[0, 1, 1] = 0.3
        f1 += rng.uniform(0.0, 0.4, size=(3, 3, 3))
        f2 = np.full((3, 3, 3), 1.0, dtype=np.float64)
        f2[1, 1, 1] = 7.0
        f2[2, 1, 1] = 7.5
        f2 += rng.uniform(0.0, 0.4, size=(3, 3, 3))
        return [f0.ravel().tolist(), f1.ravel().tolist(), f2.ravel().tolist()]

    specs = [
        ("cubical_1d_random", [12], [rng.uniform(0.0, 10.0, 12).tolist() for _ in range(3)]),
        ("cubical_2d_nonsquare_1", [4, 5], [rng.uniform(0.0, 10.0, 20).tolist() for _ in range(3)]),
        ("cubical_2d_nonsquare_2", [5, 3], [rng.uniform(-5.0, 5.0, 15).tolist() for _ in range(4)]),
        ("cubical_2d_ties_1", [4, 4], [rng.integers(0, 4, 16).astype(float).tolist() for _ in range(3)]),
        ("cubical_2d_ties_signed", [3, 5], [rng.integers(-3, 3, 15).astype(float).tolist() for _ in range(4)]),
        ("cubical_2d_ring_swap", [5, 5], make_ring_frames()),
        ("cubical_3d_nonsquare", [2, 3, 4], [rng.uniform(0.0, 10.0, 24).tolist() for _ in range(3)]),
        ("cubical_3d_cavity", [3, 3, 3], make_3d_cavity_frames()),
        ("cubical_3d_ties", [2, 3, 3], [rng.integers(0, 3, 18).astype(float).tolist() for _ in range(3)]),
        ("cubical_single_frame", [4, 3], [rng.integers(0, 5, 12).astype(float).tolist()]),
    ]

    cases = []
    for name, shape, frames in specs:
        # @topolab/tda shape is NumPy C-order (slowest axis first);
        # GUDHI CubicalComplex dimensions lists fastest axis first.
        gudhi_dims = list(reversed(shape))
        frame_cells = []
        frame_diagrams = []
        for frame in frames:
            d_map = {}
            cells_ref = None
            for p in FIELDS:
                pairs, cells = cubical_pairs_from_top(gudhi_dims, frame, p)
                d_map[str(p)] = pairs
                if cells_ref is None:
                    cells_ref = cells
            frame_cells.append(cells_ref)
            frame_diagrams.append(d_map)

        times = sample_times(len(frames))
        diagrams = []
        for t in times:
            if t.is_integer():
                diagrams.append(frame_diagrams[int(t)])
            else:
                m = int(math.floor(t))
                s = t - m
                mid_cells = (1.0 - s) * frame_cells[m] + s * frame_cells[m + 1]
                diagrams.append({
                    str(p): cubical_pairs_from_all_cells(gudhi_dims, mid_cells, p)
                    for p in FIELDS
                })
        cases.append({
            "name": name,
            "shape": shape,
            "frames": frames,
            "times": times,
            "diagrams": diagrams,
        })
    return cases


def build_rips_cases(rng):
    def walk(n, d, n_frames, step):
        pts = rng.uniform(0.0, 1.0, size=(n, d))
        clouds = [pts.copy()]
        for _ in range(n_frames - 1):
            pts = pts + rng.uniform(-step, step, size=(n, d))
            clouds.append(pts.copy())
        return clouds

    def circle_deform():
        angles = np.linspace(0.0, 2.0 * math.pi, 8, endpoint=False)
        c0 = np.column_stack([np.cos(angles), np.sin(angles)]) + rng.uniform(-0.03, 0.03, size=(8, 2))
        c1 = np.column_stack([1.6 * np.cos(angles), 0.7 * np.sin(angles)]) + rng.uniform(-0.03, 0.03, size=(8, 2))
        # Pinch middle into a figure-8-like shape
        c2 = np.column_stack([1.4 * np.cos(angles), 0.55 * np.sin(angles) * (0.3 + np.abs(np.cos(angles)))]) + rng.uniform(-0.03, 0.03, size=(8, 2))
        return [c0, c1, c2]

    def octahedron_deform():
        base = np.array([
            [1.0, 0.0, 0.0], [-1.0, 0.0, 0.0],
            [0.0, 1.0, 0.0], [0.0, -1.0, 0.0],
            [0.0, 0.0, 1.0], [0.0, 0.0, -1.0],
        ], dtype=np.float64)
        c0 = base.copy()
        c1 = base * np.array([1.2, 0.85, 1.05]) + rng.uniform(-0.05, 0.05, size=(6, 3))
        c2 = base * np.array([0.8, 1.3, 0.9]) + rng.uniform(-0.05, 0.05, size=(6, 3))
        return [c0, c1, c2]

    def integer_walk(n, d, n_frames):
        return [rng.integers(0, 5, size=(n, d)).astype(np.float64) for _ in range(n_frames)]

    specs = [
        ("rips_2d_walk_1", 2, 1, None, walk(8, 2, 3, 0.2)),
        ("rips_2d_walk_2", 2, 1, None, walk(9, 2, 4, 0.18)),
        ("rips_3d_walk_h2", 3, 2, None, walk(7, 3, 3, 0.2)),
        ("rips_2d_circle_deform", 2, 1, None, circle_deform()),
        ("rips_3d_octahedron_deform", 3, 2, None, octahedron_deform()),
        ("rips_2d_integer_ties", 2, 1, None, integer_walk(7, 2, 3)),
        ("rips_2d_threshold", 2, 1, 0.65, walk(10, 2, 3, 0.15)),
        ("rips_3d_threshold_h2", 3, 2, 1.05, walk(8, 3, 3, 0.15)),
        ("rips_4d_walk", 4, 2, None, walk(6, 4, 3, 0.18)),
        ("rips_single_frame", 2, 1, None, walk(7, 2, 1, 0.2)),
    ]

    cases = []
    for name, d, max_dim, max_edge_len, clouds in specs:
        dms = [distance_matrix(c) for c in clouds]
        threshold = math.inf if max_edge_len is None else float(max_edge_len)

        # Ensure no edge is near a finite threshold so flag membership is unambiguous.
        if math.isfinite(threshold):
            for m, dm in enumerate(dms):
                for i in range(len(dm)):
                    for j in range(i + 1, len(dm)):
                        assert abs(dm[i, j] - threshold) > 1e-6, (
                            f"{name} frame {m} edge ({i},{j}) too close to threshold {threshold}"
                        )

        # Shared flag complex: every simplex up to max_dim + 1 whose edges each
        # have length <= threshold in at least one cloud (equivalently min_m dm <= threshold).
        min_dm = np.minimum.reduce(dms)
        shared_st = gudhi.RipsComplex(
            distance_matrix=min_dm, max_edge_length=threshold
        ).create_simplex_tree(max_dimension=max_dim + 1)
        simplices = sorted(
            [sorted(int(v) for v in s) for s, _ in shared_st.get_simplices()],
            key=lambda s: (len(s), s),
        )

        # Value of every simplex of the shared flag complex at each cloud.
        frame_vals = []
        for dm in dms:
            vals = []
            for s in simplices:
                if len(s) <= 1:
                    vals.append(0.0)
                else:
                    vals.append(max(float(dm[a, b]) for a, b in itertools.combinations(s, 2)))
            frame_vals.append(vals)

        times = sample_times(len(clouds))
        diagrams = []
        for t in times:
            if t.is_integer():
                m = int(t)
                if math.isinf(threshold):
                    # Directly use GUDHI's RipsComplex on cloud m.
                    d_map = {}
                    for p in FIELDS:
                        st = gudhi.RipsComplex(
                            distance_matrix=dms[m], max_edge_length=math.inf
                        ).create_simplex_tree(max_dimension=max_dim + 1)
                        st.compute_persistence(homology_coeff_field=p, persistence_dim_max=True)
                        pairs = []
                        for dim in range(min(st.dimension(), max_dim) + 1):
                            for birth, death in st.persistence_intervals_in_dimension(dim):
                                b = float(birth)
                                e = None if math.isinf(death) else float(death)
                                if e is None or e > b:
                                    pairs.append([dim, b, e])
                        pairs.sort(key=lambda pair: (pair[0], pair[1], math.inf if pair[2] is None else pair[2]))
                        d_map[str(p)] = pairs
                    diagrams.append(d_map)
                else:
                    # Finite threshold: full shared complex valued at cloud m, and
                    # cross-check that pairs with death < threshold match GUDHI's
                    # single-cloud RipsComplex(max_edge_length=threshold).
                    d_map = {}
                    for p in FIELDS:
                        full_pairs = simplex_tree_pairs(simplices, frame_vals[m], p, max_dim=max_dim)
                        st_cut = gudhi.RipsComplex(
                            distance_matrix=dms[m], max_edge_length=threshold
                        ).create_simplex_tree(max_dimension=max_dim + 1)
                        st_cut.compute_persistence(homology_coeff_field=p, persistence_dim_max=True)
                        cut_below = sorted([
                            [dim, float(b), float(e)]
                            for dim in range(min(st_cut.dimension(), max_dim) + 1)
                            for b, e in st_cut.persistence_intervals_in_dimension(dim)
                            if math.isfinite(e) and e > b and e < threshold
                        ])
                        full_below = sorted([
                            pair for pair in full_pairs
                            if pair[2] is not None and pair[2] < threshold
                        ])
                        assert full_below == cut_below, (
                            f"{name} frame {m} Z/{p}: shared complex differs from single-cloud Rips below threshold"
                        )
                        d_map[str(p)] = full_pairs
                    diagrams.append(d_map)
            else:
                m = int(math.floor(t))
                s = t - m
                vals = [(1.0 - s) * a + s * b for a, b in zip(frame_vals[m], frame_vals[m + 1])]
                diagrams.append({
                    str(p): simplex_tree_pairs(simplices, vals, p, max_dim=max_dim)
                    for p in FIELDS
                })

        cases.append({
            "name": name,
            "d": d,
            "maxDim": max_dim,
            "maxEdgeLength": max_edge_len,
            "clouds": [c.ravel().tolist() for c in clouds],
            "times": times,
            "diagrams": diagrams,
        })
    return cases


def generate():
    rng = np.random.default_rng(SEED)
    simplicial = build_simplicial_cases(rng)
    cubical = build_cubical_cases(rng)
    rips = build_rips_cases(rng)
    return {
        "generator": "scripts/generate_vineyard_oracles.py",
        "gudhi": gudhi.__version__,
        "numpy": np.__version__,
        "seed": SEED,
        "fields": list(FIELDS),
        "interpSteps": list(INTERP_STEPS),
        "simplicial": simplicial,
        "cubical": cubical,
        "rips": rips,
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, default=DEFAULT_OUT)
    args = parser.parse_args()
    data = generate()
    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.write_text(json.dumps(data, separators=(",", ":"), allow_nan=False) + "\n")
    total = len(data["simplicial"]) + len(data["cubical"]) + len(data["rips"])
    print(f"wrote {args.output} ({total} cases)", file=sys.stderr)


if __name__ == "__main__":
    main()
