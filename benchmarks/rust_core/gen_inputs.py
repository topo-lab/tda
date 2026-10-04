#!/usr/bin/env python3
"""Inputs for the same-input comparison (benchmarks/rust_core).

The first seven arrays reproduce, value for value, the 2026-10-04 study's
pycompare/gen.py (numpy default_rng(2026), same draw order), so numbers are
comparable with that study. The extra cases use their own seed.
Raw little-endian float64 files + manifest.json go to ./data (gitignored).
"""
import json
import pathlib

import numpy as np

out = pathlib.Path(__file__).resolve().parent / "data"
out.mkdir(exist_ok=True)
man = {}


def save(name, arr, **meta):
    arr = np.ascontiguousarray(arr, dtype=np.float64)
    arr.tofile(out / f"{name}.bin")
    man[name] = {"shape": list(arr.shape), **meta}


rng = np.random.default_rng(2026)
save("rips2d_200", rng.random((200, 2)))
save("rips2d_1000", rng.random((1000, 2)))
g = rng.normal(size=(500, 3))
g /= np.linalg.norm(g, axis=1, keepdims=True)
g *= 1 + 0.05 * rng.normal(size=(500, 1))
save("sphere3d_500", g)
rng.random((10000, 3))  # alpha3d_10000 in the study: drawn to keep the stream aligned
rng.random((100000, 3))  # alpha3d_100000
save("cubical_256", rng.random((256, 256)))
H = W = 1024
yy, xx = np.mgrid[0:H, 0:W]
img = 0.05 * rng.random((H, W))
for _ in range(40):
    cx, cy, s, a = rng.random() * W, rng.random() * H, 3 + rng.random() * W / 8, rng.random() * 2 - 1
    img += a * np.exp(-((xx - cx) ** 2 + (yy - cy) ** 2) / (2 * s * s))
save("cubical_1024", img)

# Extra cases.
rng = np.random.default_rng(77)
a = rng.random(800) * 2 * np.pi
r = 1 + 0.1 * (rng.random(800) - 0.5)
save("circle2d_800", np.stack([r * np.cos(a), r * np.sin(a)], 1))
save("volume_64_noise", rng.random((64, 64, 64)))
n = 64
zz, yy, xx = np.mgrid[0:n, 0:n, 0:n]
vol = 0.01 * rng.random((n, n, n))
for _ in range(20):
    c = rng.random(3) * n
    s = 2 + rng.random() * n / 6
    vol += (rng.random() * 2 - 1) * np.exp(-((xx - c[0]) ** 2 + (yy - c[1]) ** 2 + (zz - c[2]) ** 2) / (2 * s * s))
save("volume_64_smooth", vol)

(out / "manifest.json").write_text(json.dumps(man, indent=1))
print("wrote", len(man), "arrays to", out)
