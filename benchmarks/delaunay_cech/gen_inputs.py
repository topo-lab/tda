#!/usr/bin/env python3
"""Inputs of the Delaunay–Čech benchmark: the two noisy tori of
benchmarks/python_comparison (gen_inputs.py, seed 20261005), byte for byte.

    python gen_inputs.py        # writes ./data (gitignored)

The same generator and the same draw order (200, 1000, 2000 points from one
generator), checked against the SHA-256 recorded in that benchmark's
manifest, so the timings here are on the inputs it timed.
"""
import hashlib
import json
import pathlib

import numpy as np

HERE = pathlib.Path(__file__).resolve().parent
OUT = HERE / "data"
EXPECTED_SHA256 = {
    "torus3d_200": "4ce31c189a6838fcbbd3a9df92191bef4968807d1c8b5476e71bdb29bb69e593",
    "torus3d_2000": "29ec123642a5cef8e0b1feff0dfbc7435a2d1e5a4af70fecf3b41cbf7c7136b3",
}


def torus(rng, n, R=1.0, r=0.4, noise=0.02):
    # Verbatim from benchmarks/python_comparison/gen_inputs.py.
    u = rng.random(n) * 2 * np.pi
    v = rng.random(n) * 2 * np.pi
    p = np.stack([(R + r * np.cos(v)) * np.cos(u), (R + r * np.cos(v)) * np.sin(u), r * np.sin(v)], 1)
    return p + noise * rng.normal(size=p.shape)


def main():
    OUT.mkdir(exist_ok=True)
    rng = np.random.default_rng(20261005)
    manifest = {}
    for n in (200, 1000, 2000):
        p = np.ascontiguousarray(torus(rng, n), dtype=np.float64)
        name = f"torus3d_{n}"
        if name not in EXPECTED_SHA256:
            continue
        digest = hashlib.sha256(p.tobytes()).hexdigest()
        if digest != EXPECTED_SHA256[name]:
            raise SystemExit(f"{name}: sha256 {digest} is not the python_comparison input")
        p.tofile(OUT / f"{name}.bin")
        manifest[name] = {"file": f"{name}.bin", "shape": list(p.shape), "sha256": digest}
    (OUT / "manifest.json").write_text(json.dumps(manifest, indent=1) + "\n")
    print(f"wrote {OUT}: {', '.join(manifest)} (sha256 as in python_comparison)")


if __name__ == "__main__":
    main()
