#!/usr/bin/env python3
"""Inputs for the tda-wasm vs Python comparison (benchmarks/python_comparison).

Every input either side reads is written here, once, as a raw little-endian
array file plus an entry in data/manifest.json (dtype, shape, sha256). Both
runners read these files; neither generates data of its own, so the two sides
always see the same bytes. Derived parameters that both sides must share
(thresholds, grids, the target pair of the volume-optimal-cycle case) are
computed here too and stored in the manifest.

    python gen_inputs.py            # writes ./data (gitignored)

Needs numpy and gudhi (the Rips complexes behind the persistence and zigzag
inputs, and the reference pair of the volume-optimal-cycle case, are built
with GUDHI here, outside every timer).
"""
import hashlib
import json
import pathlib

import numpy as np
import gudhi

HERE = pathlib.Path(__file__).resolve().parent
OUT = HERE / "data"
OUT.mkdir(exist_ok=True)
MAN = {"datasets": {}, "params": {}}


def save(name, arr, dtype=np.float64, **meta):
    arr = np.ascontiguousarray(arr, dtype=dtype)
    path = OUT / f"{name}.bin"
    arr.tofile(path)
    MAN["datasets"][name] = {
        "file": path.name,
        "dtype": np.dtype(dtype).name,
        "shape": list(arr.shape),
        "sha256": hashlib.sha256(arr.tobytes()).hexdigest(),
        **meta,
    }
    return arr


def torus(rng, n, R=1.0, r=0.4, noise=0.02):
    u = rng.random(n) * 2 * np.pi
    v = rng.random(n) * 2 * np.pi
    p = np.stack([(R + r * np.cos(v)) * np.cos(u), (R + r * np.cos(v)) * np.sin(u), r * np.sin(v)], 1)
    return p + noise * rng.normal(size=p.shape)


def dist_matrix(p):
    # Exact formula, double precision: sqrt of the sum of squared differences.
    diff = p[:, None, :] - p[None, :, :]
    return np.sqrt((diff * diff).sum(-1))


def smooth_field(rng, shape, bumps, noise):
    grids = np.meshgrid(*[np.arange(s, dtype=np.float64) for s in shape], indexing="ij")
    f = noise * rng.random(shape)
    m = max(shape)
    for _ in range(bumps):
        c = [rng.random() * s for s in shape]
        s = 2 + rng.random() * m / 8
        a = rng.random() * 2 - 1
        d2 = sum((g - ci) ** 2 for g, ci in zip(grids, c))
        f += a * np.exp(-d2 / (2 * s * s))
    return f


def diagram(rng, n):
    """Finite diagram, half H0 and half H1: [dim, birth, death] rows."""
    dims = np.repeat([0.0, 1.0], [n - n // 2, n // 2])
    b = rng.random(n) * 0.9
    pers = np.minimum(rng.exponential(0.08, n), 0.999 - b) + 1e-4
    return np.stack([dims, b, b + pers], 1)


def save_complex(name, simplices):
    """A filtered complex as CSR arrays, in the order given (GUDHI filtration order)."""
    verts = np.fromiter((v for s, _ in simplices for v in s), dtype=np.int32)
    sizes = np.fromiter((len(s) for s, _ in simplices), dtype=np.int64)
    offsets = np.concatenate([[0], np.cumsum(sizes)]).astype(np.uint32)
    filts = np.fromiter((f for _, f in simplices), dtype=np.float64)
    save(f"{name}_vertices", verts, np.int32)
    save(f"{name}_offsets", offsets, np.uint32)
    save(f"{name}_filtrations", filts)
    counts = np.bincount(sizes - 1).tolist()
    return {"num_simplices": len(simplices), "per_dim": counts}


def window_zigzag(simplices, n, w):
    """Sliding-window Rips zigzag, the `window` shape of test/fixtures/zigzag_filtrations.mjs.

    Step k holds the Rips complex of vertices [k, k + w). Moving the window
    removes every simplex containing vertex k (cofaces first) and inserts every
    simplex whose largest vertex is k + w (faces first). Filtration value =
    step index. Cell id = index into `simplices`.
    """
    key = {tuple(s): i for i, (s, _) in enumerate(simplices)}
    dim = [len(s) - 1 for s, _ in simplices]
    bd = [[] if len(s) == 1 else [key[tuple(s[:j] + s[j + 1:])] for j in range(len(s))] for s, _ in simplices]
    by_max, by_min = {}, {}
    for i, (s, _) in enumerate(simplices):
        mx, mn = max(s), min(s)
        if mx - mn >= w:
            continue
        by_max.setdefault(mx, []).append(i)
        by_min.setdefault(mn, []).append(i)
    ops = []  # (op_type, cell_id, dim, filtration, boundary)
    t = 0

    def ins(i):
        ops.append((0, i, dim[i], float(t), bd[i]))

    def rem(i):
        ops.append((1, i, dim[i], float(t), []))

    for v in range(w):
        for i in sorted(by_max.get(v, []), key=lambda i: dim[i]):
            ins(i)
    for k in range(n - w):
        t += 1
        for i in sorted(by_min.get(k, []), key=lambda i: -dim[i]):
            rem(i)
        t += 1
        for i in sorted(by_max.get(k + w, []), key=lambda i: dim[i]):
            ins(i)
    return ops


def save_zigzag(name, points, r, w):
    st = gudhi.RipsComplex(points=points, max_edge_length=r).create_simplex_tree(max_dimension=2)
    simplices = [(s, f) for s, f in st.get_filtration()]
    ops = window_zigzag(simplices, len(points), w)
    header = np.array([[o[0], o[1], o[2], len(o[4])] for o in ops], dtype=np.int32)
    filt = np.array([o[3] for o in ops], dtype=np.float64)
    bnd = np.array([b for o in ops for b in o[4]], dtype=np.int32)
    cells = np.full((len(simplices), 3), -1, dtype=np.int32)
    for i, (s, _) in enumerate(simplices):
        cells[i, : len(s)] = s
    save(f"{name}_ops", header, np.int32)
    save(f"{name}_filtration", filt)
    save(f"{name}_boundary", bnd, np.int32)
    save(f"{name}_cells", cells, np.int32)
    live, peak = 0, 0
    for o in ops:
        live += 1 if o[0] == 0 else -1
        peak = max(peak, live)
    return {"num_ops": len(ops), "num_cells": len(simplices), "max_live_cells": peak,
            "steps": int(filt[-1]) + 1, "rips_radius": r, "window": w, "points": len(points)}


def noisy_circle(rng, n):
    t = 2 * np.pi * np.arange(n) / n
    return np.stack([np.cos(t), np.sin(t)], 1) + 0.05 * (rng.random((n, 2)) - 0.5)


P = MAN["params"]
rng = np.random.default_rng(20261005)

# --- point clouds -----------------------------------------------------------
for n in (200, 1000, 2000):
    p = save(f"torus3d_{n}", torus(rng, n), kind="torus R=1 r=0.4 noise 0.02")
    save(f"dm_torus3d_{n}", dist_matrix(p), kind="dense Euclidean distance matrix of torus3d_%d" % n)
for n in (200, 300, 5000, 10000, 100000):
    save(f"cube3d_{n}", rng.random((n, 3)), kind="uniform in [0,1]^3")
for n in (100, 1000):
    save(f"kfold3d_{n}", rng.uniform(-1, 1, (n, 3)), kind="uniform in [-1,1]^3")

# --- complexes for the persistence-of-a-complex functions ---------------------
for n, thr in ((200, 0.7), (2000, 0.3)):
    pts = np.fromfile(OUT / f"torus3d_{n}.bin").reshape(n, 3)
    st = gudhi.RipsComplex(points=pts, max_edge_length=thr).create_simplex_tree(max_dimension=3)
    simplices = list(st.get_filtration())
    info = save_complex(f"ripscplx_{n}", simplices)
    filts = np.array([f for _, f in simplices])
    P[f"ripscplx_{n}"] = {
        **info,
        "source": f"GUDHI RipsComplex(torus3d_{n}, max_edge_length={thr}).create_simplex_tree(max_dimension=3)",
        # computeBettiNumbers: the median filtration value of the complex.
        "betti_value": float(np.median(filts)),
    }
    # computeBettiCurve grid: strictly increasing, off the filtration values' grid.
    res = 100 if n == 200 else 1000
    save(f"bettigrid_{n}", np.linspace(0.0, thr * 1.05, res) + 1e-7)

# --- diagrams -----------------------------------------------------------------
for tag, n in (("S", 200), ("L", 5000)):
    save(f"dgm_dist_{tag}_a", diagram(rng, n))
    save(f"dgm_dist_{tag}_b", diagram(rng, n))
for tag, n, res, pix in (("S", 200, 100, 20), ("L", 10000, 1000, 50)):
    save(f"dgm_rep_{tag}", diagram(rng, n))
    save(f"landgrid_{tag}", np.linspace(0.0, 1.0, res))
    P[f"image_{tag}"] = {"resolution": [pix, pix], "bounds": [0.0, 1.0, 0.0, 1.0], "sigma": 0.05, "weightPower": 1.0}
    P[f"landscape_{tag}"] = {"level": 2, "points": res, "range": [0.0, 1.0]}

# --- images and volumes -------------------------------------------------------
for s in (64, 512, 1024):
    save(f"img2d_{s}", smooth_field(rng, (s, s), 40, 0.05), kind="sum of 40 Gaussian bumps + 0.05 uniform noise; row-major (y, x)")
for s in (16, 64, 128):
    save(f"vol3d_{s}", smooth_field(rng, (s, s, s), 20, 0.01), kind="sum of 20 Gaussian bumps + 0.01 uniform noise; row-major (z, y, x)")

# --- zigzag -------------------------------------------------------------------
P["zigzag_S"] = save_zigzag("zz_S", noisy_circle(rng, 200), 0.3, 40)
P["zigzag_L"] = save_zigzag("zz_L", noisy_circle(rng, 1600), 0.05, 100)

# --- volume-optimal cycles: target pair = the most persistent H2 pair --------
for n in (200, 5000):
    pts = np.fromfile(OUT / f"cube3d_{n}.bin").reshape(n, 3)
    st = gudhi.AlphaComplex(points=pts, precision="exact").create_simplex_tree()
    st.compute_persistence(homology_coeff_field=2, persistence_dim_max=True)
    h2 = st.persistence_intervals_in_dimension(2)
    i = int(np.argmax(h2[:, 1] - h2[:, 0]))
    P[f"voc_{n}"] = {"birth": float(h2[i, 0]), "death": float(h2[i, 1]), "num_h2_pairs": int(len(h2)),
                     "source": "GUDHI AlphaComplex(precision='exact') of cube3d_%d, most persistent H2 pair" % n}

# --- added for the engine-routing run (drawn last, so every array above is unchanged) ---
# The exact Wasserstein solver of the routed build refuses more than 2^24 arcs,
# i.e. diagrams above 4,095 points a side; 4,000 is the largest round size it takes.
save("dgm_dist_L4000_a", diagram(rng, 4000))
save("dgm_dist_L4000_b", diagram(rng, 4000))

(OUT / "manifest.json").write_text(json.dumps(MAN, indent=1))
print("wrote", len(MAN["datasets"]), "arrays to", OUT)
for k, v in P.items():
    print(k, json.dumps(v)[:200])
